"""Exercise real FASTQ projection, primary sorting, two sidecars, and disabled mode."""
import argparse, importlib.util, gzip, shutil, json
from pathlib import Path

def main():
    ap=argparse.ArgumentParser()
    for k in ['module','fixtures','out']:ap.add_argument('--'+k,type=Path,required=True)
    ap.add_argument('--format',choices=['v2','v3'],default='v2')
    ap.add_argument('--staging',choices=['disk','memory'],default='disk')
    ap.add_argument('--window',type=int,default=16)
    a=ap.parse_args();d=a.out.resolve();d.mkdir(parents=True);(d/'sort').mkdir()
    spec=importlib.util.spec_from_file_location('precellar',a.module);p=importlib.util.module_from_spec(spec);spec.loader.exec_module(p)
    for name in ['reference.fa','expected.tsv','genes.json']:shutil.copyfile(a.fixtures/name,d/name)
    text=(Path(__file__).resolve().parents[1]/'precellar-core/data/test4.yaml').read_text()
    for b,seq in [('hp','A'),('rt','G')]:
        wl=d/('sci_RNA_seq3-'+b+'.txt.gz')
        with gzip.open(wl,'wt') as f:f.write(seq*10+'\n')
        text=text.replace('url: '+wl.name,'url: '+str(wl))
    (d/'assay.yaml').write_text(text)
    aligner=p.aligners.Minimap2(str(d/'idx.mmi'),fasta=str(d/'reference.fa'),build_if_missing=True,preset='sr')
    for invalid in [0,8193]:
        try:
            p.sinks.ScRnaUcfSink(str(d/'invalid.ucf'),storage='v2',end_evidence=True,end_block_rows=invalid)
        except (ValueError,RuntimeError) as exc:
            assert 'end_block_rows' in str(exc)
        else:
            raise AssertionError('invalid evidence block size accepted')
    for on,snv,threads in [(False,False,1),(False,True,1),(True,False,1),(True,True,2)]:
        assay=p.Assay(str(d/'assay.yaml'))
        for k in ['R1','R2']:assay.update_read(k,fastq=str((a.fixtures/(k+'.fastq')).resolve()))
        name='rna' if on and snv else f'case{int(on)}{int(snv)}'
        output=d/(name+'.ucf')
        sink=p.sinks.ScRnaUcfSink(str(output),storage='v2',end_evidence=on,end_staging=a.staging,end_format=a.format,end_memory_mb=128,end_window=a.window,end_block_rows=3,compute_snv=snv,sort_chunk_size=2,chunk_rows=2)
        report=p.FastqPipeline(assay,modality='rna').with_sequencing_type('short-read').align_with(aligner,num_threads=threads,chunk_size=2,temp_dir=str(d/'sort')).run_sink(sink)
        assert report['sc_rna_ucf']['records_stored']==6,report
        assert output.with_suffix('.ends').exists()==on
        if on:
            with output.with_suffix('.ends').open('rb') as evidence:
                assert evidence.read(8)==('RNAENDS'+a.format[-1]).encode()
            stats=report['sc_rna_ucf']['end_sort']
            assert stats['rows']==6 and (stats['scratch_peak_bytes']>0)==(a.staging=='disk'),stats
            assert not any((d/'sort').iterdir())
        assert Path(str(output)+'.evidence.tsv.zst').exists()==snv
        (d/(name+'.json')).write_text(json.dumps(report,indent=2))
if __name__=='__main__':main()
