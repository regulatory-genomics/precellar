# seqspec Templates & Standard Sequences

Templates live in `templates/<name>.yaml` inside this skill directory. Load any template directly with `precellar.Assay("<skill_dir>/templates/<name>.yaml")` (or pass a raw GitHub URL). Pick the closest chemistry, then adjust barcode/UMI lengths, whitelist paths (`assay.update_region(...)`), and reads (`assay.add_illumina_reads(...)` / `assay.add_long_reads(...)` + `assay.update_read(...)`).

## Short-Read · Single-Modal

| Template | Modality | Strandedness | Key Library Structure (5'→3') | Typical Use |
| --- | --- | --- | --- | --- |
| `10x_rna_v1` | rna | — (set) | P5-i5(8)-TruSeqR1(33)-cDNA-UMI(10)-TruSeqR2-BC(14, i7)-P7 | Legacy 10x v1 |
| `10x_rna_v2` | rna | reverse | P5-TruSeqR1-BC(16)-UMI(10)-polyT-cDNA-TruSeqR2-i7(8)-P7 | 10x 3' v2 |
| `10x_rna_v3` | rna | reverse | P5-TruSeqR1-BC(16)-UMI(12)-polyT-cDNA-TruSeqR2-i7(8)-P7 | 10x 3' v3 (most common) |
| `10x_rna_v4` | rna | reverse | Same as v3 with v4 whitelist | 10x GEM-X v4 |
| `seekone_dd_rna_3p` | rna | reverse | P5-TruSeqR1-BC(17)-UMI(12)-polyT-cDNA-TruSeqR2-i7-P7 | SeekOne ddRNA 3' |
| `dnbelabc4_rna_v1_dark` | rna | reverse | DNBelab C4 RNA v1 (dark cycle) | MGI/DNBelab C4 RNA |
| `10x_atac` | atac | — | P5-BC(16)-linker(8)-NexteraR1-gDNA-NexteraR2-i7(8)-P7 | 10x scATAC |
| `dnbelabc4_atac_v1` | atac | — | DNBelab C4 ATAC v1 | MGI/DNBelab C4 ATAC |
| `generic_atac` | atac | — | P5-custom_read1(34)-gDNA-custom_read2(34)-BC(22)-P7 | Custom ATAC (BC in I1) |
| `dscATAC` | atac | — | P5-R1_primer-BC1(7)-phase(0-4)-L1-BC2(7)-L2-BC3(7)-s5-ME1-gDNA-ME2-s7-i7-P7 | SureCell / dscATAC |
| `scifi_atac` | atac | — | P5-gem_bc(16)-custom_R1-tn5_A(5)-ME1-gDNA-ME2-tn5_B(5)-custom_R2-i7-P7 | scifi-ATAC |
| `mars_seq` | rna | — (set) | P5-TruSeqR1-plate_bc(4)-cDNA-polyA-UMI(8)-BC(7)-TruSeqR2-P7 | MARS-seq |
| `smartseq2` | rna | unstranded | P5-i5(10)-s5-ME1-cDNA-ME2-s7-i7(8)-pseudo_bc(4-10)-P7 | Smart-seq2 (no UMI) |
| `sci_rna_seq3` | rna | — (set) | P5-i5-i5_primer-hairpin_bc(9-10)-linker(6)-UMI(8)-rt_bc(10)-polyT-cDNA-ME-s7-i7 | sci-RNA-seq3 |
| `stereo_seq_cid25_umi10` | spatial | — | Spatial CID(25)-UMI(10)-cDNA | Stereo-seq spatial |

## Short-Read · Multi-Modal

| Template | Modalities | Strandedness | Notes |
| --- | --- | --- | --- |
| `10x_rna_atac` | rna + atac | reverse | 10x Multiome |
| `seekone_dd_rna_atac` | rna + atac | reverse | SeekOne Multiome (17 bp BC, ATAC has 12 bp UMI + 43 bp variable linker) |
| `droplet_paired_tag` | rna + atac | reverse | Droplet Paired-Tag (similar to 10x Multiome) |
| `HiRES` | rna + dna | — | DNA top-level `region_id` is `hic` (`region_type: dna`) |
| `share_seq` | atac + rna | **forward** | 3×8 bp combinatorial barcodes separated by 15/30/30 bp linkers |
| `snare_seq` | rna + atac | — (set) | 12 bp BC + 8 bp UMI on both branches |

## Long-Read

| Template | Modality | Notes |
| --- | --- | --- |
| `10x_rna_v3_flt_seq` | rna | ONT 10x 3' v3.1 full-length cDNA (FLT-seq / BLAZE; `strand: unstranded`, TSO at 3' end of cDNA) |
| `scNanoATAC` | atac | ONT ATAC with dual barcodes on both 5' and 3' ends (`reverse_complement: true` on 3' copies, shared `name` for consensus) |

## Standard Primer & Adapter Sequences (5'→3' Forward)

Use this table instead of transcribing bases by eye from diagrams:

| Name | Sequence (5'→3') | Len | `region_type` |
| --- | --- | --- | --- |
| Illumina P5 | `AATGATACGGCGACCACCGAGATCTACAC` | 29 | `illumina_p5` |
| Illumina P7 | `ATCTCGTATGCCGTCTTCTGCTTG` | 24 | `illumina_p7` |
| TruSeq R1 (v2/v3/v4) | `TCTTTCCCTACACGACGCTCTTCCGATCT` | 29 | `truseq_read1` |
| TruSeq R1 (v1) | `ACACTCTTTCCCTACACGACGCTCTTCCGATCT` | 33 | `truseq_read1` |
| TruSeq R2 | `AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC` | 34 | `truseq_read2` |
| Nextera R1 | `TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG` | 33 | `nextera_read1` |
| Nextera R2 | `CTGTCTCTTATACACATCTCCGAGCCCACGAGAC` | 34 | `nextera_read2` |
| s5 | `TCGTCGGCAGCGTC` | 14 | `s5` |
| s7 | `CCGAGCCCACGAGAC` | 15 | `s7` |
| ME1 | `AGATGTGTATAAGAGACAG` | 19 | `me1` / `custom_primer` |
| ME2 | `CTGTCTCTTATACACATCT` | 19 | `me2` / `custom_primer` |
| TSO (10x BLAZE) | `TGTACTCTGCGTTGATACCACTGCTT` | 26 | `named` |
| 10x ATAC linker | `CGCGTCTG` | 8 | `linker` |
| 10x adapter / FLT | `CTACACGACGCTCTTCCGATCT` | 22 | `linker` / `named` |
| FLT prefix (BLAZE) | `ACTAAAGGCCATTACGGC` | 18 | `custom_primer` |
