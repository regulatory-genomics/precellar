//! Native spatial barcode layouts; currently the Stereo-seq CID25 exact profile.
mod stage;
mod stereo;
pub use stage::SpatialBarcodeStage;
#[cfg(test)]
pub(crate) use stereo::tests::mask as test_mask;

use anyhow::Result;
use std::path::{Path, PathBuf};

/// Reject unsupported read structures before opening a potentially huge FASTQ.
pub fn validate_assay(assay: &seqspec::Assay) -> Result<()> {
    use anyhow::{ensure, Context};
    use seqspec::{Modality, Strand};
    ensure!(
        assay.modalities.contains(&Modality::Spatial),
        "assay must declare spatial modality"
    );
    assay.validate_short_read_strands(&Modality::Spatial)?;
    let reads: Vec<_> = assay
        .iter_reads(Modality::Spatial)
        .map(|read| {
            assay
                .get_segments(&read.read_id)
                .map(|info| (read, info))
                .with_context(|| format!("invalid spatial read layout: {}", read.read_id))
        })
        .collect::<Result<_>>()?;
    ensure!(
        reads.len() == 2,
        "Stereo-seq CID25 profile requires two physical reads"
    );
    let mut metadata = 0;
    let mut target = 0;
    for (read, info) in reads {
        let elems: Vec<_> = info.iter().collect();
        if read.min_len == 35
            && read.max_len == 35
            && read.strand == Strand::Pos
            && elems.len() == 2
            && elems[0].is_barcode()
            && elems[1].is_umi()
            && elems[0].sequence_type == seqspec::SequenceType::Random
            && elems[0].min_len() == 25
            && elems[0].max_len() == 25
            && elems[1].min_len() == 10
            && elems[1].max_len() == 10
        {
            metadata += 1;
        } else if read.min_len == 100
            && read.max_len == 100
            && read.strand != Strand::Unstranded
            && elems.len() == 1
            && elems[0].region_type == seqspec::RegionType::Cdna
            && elems[0].min_len() == 100
            && elems[0].max_len() == 100
        {
            target += 1;
        }
    }
    ensure!(
        metadata == 1 && target == 1,
        "expected forward CID25+UMI10 read and one cDNA100 read"
    );
    Ok(())
}

#[derive(Debug)]
pub struct SpatialLayout {
    index: Vec<(u64, u64)>,
    pub bin_size: u32,
    pub pitch_nm: u32,
    pub mask: PathBuf,
    pub dnb_info: Vec<u32>,
}

#[derive(Debug, PartialEq, Eq)]
pub enum CidMatch {
    Position(u32, u32),
    Unmatched,
    Ambiguous,
    Invalid,
}

impl SpatialLayout {
    pub(crate) fn write_metadata(
        &self,
        adata: &anndata::AnnData<anndata_hdf5::H5>,
        bins: &[(u32, u32)],
        provenance: &str,
    ) -> Result<()> {
        use anndata::{data::Mapping, AnnDataOp, AxisArraysOp, Data, ElemCollectionOp};
        use std::collections::HashMap;
        let coords = ndarray::Array2::from_shape_vec(
            (bins.len(), 2),
            bins.iter().flat_map(|&(x, y)| self.center(x, y)).collect(),
        )?;
        adata.obsm().add("spatial", coords)?;
        adata.set_obs(polars::df!(
            "array_col" => bins.iter().map(|&(x,_)| x * self.bin_size).collect::<Vec<_>>(),
            "array_row" => bins.iter().map(|&(_,y)| y * self.bin_size).collect::<Vec<_>>(),
        )?)?;
        let metadata: HashMap<String, Data> = HashMap::from([
            ("schema_version".into(), 1u32.into()),
            ("platform".into(), "stereo-seq".to_owned().into()),
            (
                "profile".into(),
                "stereo-seq-cid25-umi10-exact".to_owned().into(),
            ),
            ("coordinate_system".into(), "mask-local".to_owned().into()),
            ("units".into(), "um".to_owned().into()),
            ("pitch_nm".into(), self.pitch_nm.into()),
            ("bin_size".into(), self.bin_size.into()),
            ("bin_origin".into(), ndarray::arr1(&[0u32, 0]).into()),
            (
                "coordinate_anchor".into(),
                "mean-grid-point-center".to_owned().into(),
            ),
            (
                "mask".into(),
                self.mask.to_string_lossy().into_owned().into(),
            ),
            ("dataset".into(), "bpMatrix_1".to_owned().into()),
            (
                "dnbInfo".into(),
                ndarray::Array1::from(self.dnb_info.clone()).into(),
            ),
            (
                "decoder_source_revision".into(),
                "STOmics/ST_BarcodeMap@075b272bbdf9a3cf81fad50c3c1e85bbcad3cf86"
                    .to_owned()
                    .into(),
            ),
            ("provenance_json".into(), provenance.to_owned().into()),
        ]);
        adata
            .uns()
            .add("precellar_spatial", Mapping::from(metadata))?;
        Ok(())
    }
    pub fn stereo_seq(mask: impl AsRef<Path>, bin_size: u32) -> Result<Self> {
        stereo::load(mask.as_ref(), bin_size)
    }

    pub fn locate(&self, cid: &[u8]) -> CidMatch {
        let Some(code) = stereo::encode(cid) else {
            return CidMatch::Invalid;
        };
        if cid.iter().all(|&b| b == b'T') {
            return CidMatch::Invalid;
        }
        match self.index.binary_search_by_key(&code, |entry| entry.0) {
            Ok(i) if self.index[i].1 == u64::MAX => CidMatch::Ambiguous,
            Ok(i) => {
                let pos = self.index[i].1;
                CidMatch::Position((pos >> 32) as u32, pos as u32)
            }
            Err(_) => CidMatch::Unmatched,
        }
    }

    pub fn bin(&self, x: u32, y: u32) -> (u32, u32) {
        (x / self.bin_size, y / self.bin_size)
    }

    pub fn center(&self, bx: u32, by: u32) -> [f64; 2] {
        let n = self.bin_size as f64;
        [bx, by].map(|b| (b as f64 * n + (n - 1.0) / 2.0) * self.pitch_nm as f64 / 1000.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use anndata::{AnnData, AnnDataOp};
    use anndata_hdf5::H5;

    #[test]
    fn spatial_assay_rejects_other_chemistries() -> Result<()> {
        let mut assay =
            seqspec::Assay::from_path("../skills/precellar-usage/templates/stereo_seq_cid25_umi10.yaml")?;
        validate_assay(&assay)?;
        assay.sequence_spec.get_mut("R1").unwrap().max_len = 50;
        assert!(validate_assay(&assay).is_err());
        assay.sequence_spec.get_mut("R1").unwrap().max_len = 35;
        assay.sequence_spec.get_mut("R2").unwrap().strand = seqspec::Strand::Unstranded;
        assert!(validate_assay(&assay).is_err());
        assay.sequence_spec.get_mut("R2").unwrap().strand = seqspec::Strand::Neg;
        assay.sequence_spec.get_mut("R2").unwrap().primer_id = "missing".into();
        assert!(validate_assay(&assay).is_err());
        Ok(())
    }

    #[test]
    fn spatial_metadata_matches_output_rows() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let mask = dir.path().join("mask.h5");
        stereo::tests::mask(&mask, &[38220, 55860, 25, 500], (2, 2, 1), &[(0, 1, 1)])?;
        let layout = SpatialLayout::stereo_seq(mask, 50)?;
        let output = dir.path().join("counts.h5ad");
        let adata: AnnData<H5> = AnnData::new(&output)?;
        adata.set_x(ndarray::arr2(&[[2u32], [1]]))?;
        adata.set_obs_names(vec!["bin:1:0".to_string(), "bin:0:2".into()].into())?;
        layout.write_metadata(&adata, &[(1, 0), (0, 2)], "{}")?;
        adata.close()?;
        let f = hdf5_metno::File::open(output)?;
        assert!(f.link_exists("obsm/spatial"));
        assert_eq!(
            f.dataset("obsm/spatial")?.read_2d::<f64>()?,
            ndarray::arr2(&[[37.25, 12.25], [12.25, 62.25]])
        );
        assert_eq!(f.dataset("obs/array_col")?.read_raw::<u32>()?, [50, 0]);
        assert_eq!(
            f.dataset("uns/precellar_spatial/bin_size")?
                .read_scalar::<u32>()?,
            50
        );
        Ok(())
    }
}
