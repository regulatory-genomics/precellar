use super::*;
use anyhow::{ensure, Context};
use hdf5_metno::File;
use ndarray::s;
use rayon::prelude::*;

pub(super) fn encode(cid: &[u8]) -> Option<u64> {
    if cid.len() != 25 {
        return None;
    }
    cid.iter().enumerate().try_fold(0, |code, (i, base)| {
        let bits = match base {
            b'A' => 0,
            b'C' => 1,
            b'T' => 2,
            b'G' => 3,
            _ => return None,
        };
        Some(code | (bits << (2 * i)))
    })
}

pub(super) fn load(mask: &Path, bin_size: u32) -> Result<SpatialLayout> {
    ensure!(bin_size > 0, "bin_size must be greater than zero");
    let f = File::open(mask).with_context(|| format!("cannot open mask '{}'", mask.display()))?;
    ensure!(
        f.member_names()?
            .iter()
            .filter(|n| n.starts_with("bpMatrix"))
            .count()
            == 1,
        "only a single bpMatrix_1 dataset is supported"
    );
    let d = f.dataset("bpMatrix_1")?;
    let shape = d.shape();
    ensure!(
        shape.len() == 3 && shape[2] == 1 && shape[0] > 0 && shape[1] > 0,
        "expected bpMatrix_1 shape [height,width,1]"
    );
    ensure!(
        shape[0] < u32::MAX as usize && shape[1] < u32::MAX as usize,
        "mask dimensions exceed coordinate range"
    );
    ensure!(d.dtype()?.is::<u64>(), "bpMatrix_1 must be uint64");
    let attr = d.attr("dnbInfo")?;
    ensure!(attr.shape().len() == 1, "dnbInfo must be a vector");
    ensure!(attr.dtype()?.is::<u32>(), "dnbInfo must be uint32");
    let info = attr.read_raw::<u32>()?;
    ensure!(
        info.len() == 4 || (info.len() == 6 && info[4..] == [0, 0]),
        "unsupported dnbInfo profile"
    );
    ensure!(
        info[2] == 25 && info[3] > 0,
        "expected CID25 and positive pitch_nm"
    );
    let slots = shape[0]
        .checked_mul(shape[1])
        .context("mask size overflow")?;
    // shortcut: in-memory 16-byte entries; use a disk index when mask + STAR exceeds RAM.
    let mut index = Vec::new();
    index
        .try_reserve_exact(slots)
        .context("cannot allocate spatial index")?;
    let chunks = d.chunk().unwrap_or_else(|| vec![1024, 1024, 1]);
    for y0 in (0..shape[0]).step_by(chunks[0]) {
        for x0 in (0..shape[1]).step_by(chunks[1]) {
            let tile = d.read_slice_2d::<u64, _>(s![
                y0..(y0 + chunks[0]).min(shape[0]),
                x0..(x0 + chunks[1]).min(shape[1]),
                0
            ])?;
            for ((y, x), &cid) in tile.indexed_iter() {
                ensure!(cid < (1u64 << 50), "CID exceeds 25-base encoding");
                if cid != 0 {
                    let pos = (((x0 + x) as u64) << 32) | ((y0 + y) as u64);
                    index.push((cid, pos));
                }
            }
        }
    }
    ensure!(!index.is_empty(), "mask contains no nonzero CIDs");
    crate::threads::run(|| index.par_sort_unstable_by_key(|entry| entry.0));
    index.dedup_by(|next, prev| {
        if next.0 != prev.0 {
            return false;
        }
        if next.1 != prev.1 {
            prev.1 = u64::MAX;
        }
        true
    });
    Ok(SpatialLayout {
        index,
        bin_size,
        pitch_nm: info[3],
        mask: mask.canonicalize()?,
        dnb_info: info,
    })
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use hdf5_metno::File;
    use ndarray::Array3;

    // Golden ATCG little-endian values derived from the upstream C++ seqEncode.
    #[test]
    fn spatial_encoding_golden() {
        for (seq, want) in [
            ("CAAAAAAAAAAAAAAAAAAAAAAAA", 1),
            ("TAAAAAAAAAAAAAAAAAAAAAAAA", 2),
            ("GAAAAAAAAAAAAAAAAAAAAAAAA", 3),
            ("ACAAAAAAAAAAAAAAAAAAAAAAA", 4),
            ("AAAAAAAAAAAAAAAAAAAAAAAAC", 1u64 << 48),
        ] {
            assert_eq!(encode(seq.as_bytes()), Some(want));
        }
        assert_eq!(encode(b"ACGT"), None);
        assert_eq!(encode(b"NAAAAAAAAAAAAAAAAAAAAAAAA"), None);
    }

    pub(crate) fn mask(
        path: &Path,
        attrs: &[u32],
        shape: (usize, usize, usize),
        values: &[(usize, usize, u64)],
    ) -> Result<()> {
        let f = File::create(path)?;
        let mut data = Array3::<u64>::zeros(shape);
        for &(y, x, cid) in values {
            data[[y, x, 0]] = cid;
        }
        let d = f
            .new_dataset_builder()
            .with_data(&data)
            .chunk((2, 2, 1))
            .deflate(1)
            .create("bpMatrix_1")?;
        d.new_attr_builder().with_data(attrs).create("dnbInfo")?;
        Ok(())
    }

    #[test]
    fn spatial_layout_coordinates_ambiguity_and_boundaries() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("mask.h5");
        mask(
            &path,
            &[38220, 55860, 25, 500, 0, 0],
            (102, 102, 1),
            &[
                (3, 49, 1),
                (5, 50, 2),
                (6, 99, 3),
                (7, 100, 4),
                (1, 1, 5),
                (2, 2, 5),
            ],
        )?;
        let layout = SpatialLayout::stereo_seq(&path, 50)?;
        assert_eq!(
            layout.locate(b"CAAAAAAAAAAAAAAAAAAAAAAAA"),
            CidMatch::Position(49, 3)
        );
        assert_eq!(
            layout.locate(b"TAAAAAAAAAAAAAAAAAAAAAAAA"),
            CidMatch::Position(50, 5)
        );
        assert_eq!(
            layout.locate(b"CCAAAAAAAAAAAAAAAAAAAAAAA"),
            CidMatch::Ambiguous
        );
        assert_eq!(
            layout.locate(b"TTAAAAAAAAAAAAAAAAAAAAAAA"),
            CidMatch::Unmatched
        );
        assert_eq!(
            layout.locate(b"AAAAAAAAAAAAAAAAAAAAAAAAA"),
            CidMatch::Unmatched
        );
        assert_eq!(
            layout.locate(b"TTTTTTTTTTTTTTTTTTTTTTTTT"),
            CidMatch::Invalid
        );
        assert_eq!(layout.locate(b"NA"), CidMatch::Invalid);
        assert_eq!(layout.bin(49, 3), (0, 0));
        assert_eq!(layout.bin(50, 99), (1, 1));
        assert_eq!(layout.bin(100, 100), (2, 2));
        assert_eq!(layout.center(1, 0), [37.25, 12.25]);
        let native = SpatialLayout::stereo_seq(&path, 1)?;
        assert_eq!(native.center(49, 3), [24.5, 1.5]);
        assert_eq!(native.dnb_info[0], 38220);
        assert!(SpatialLayout::stereo_seq(&path, 0).is_err());
        Ok(())
    }

    #[test]
    fn spatial_layout_rejects_unknown_profiles() -> Result<()> {
        let dir = tempfile::tempdir()?;
        for (i, attrs) in [
            vec![0, 0, 24, 500],
            vec![0, 0, 25, 0],
            vec![0, 0, 25, 500, 1, 0],
            vec![0, 0, 25],
        ]
        .iter()
        .enumerate()
        {
            let path = dir.path().join(format!("{i}.h5"));
            mask(&path, attrs, (2, 2, 1), &[(0, 1, 1)])?;
            assert!(SpatialLayout::stereo_seq(path, 1).is_err());
        }
        Ok(())
    }

    #[test]
    fn spatial_layout_rejects_malformed_hdf5() -> Result<()> {
        let dir = tempfile::tempdir()?;
        for case in 0..7 {
            let path = dir.path().join(format!("case{case}.h5"));
            {
                let f = File::create(&path)?;
                let shape = match case {
                    0 => vec![2, 2],
                    1 => vec![2, 2, 2],
                    _ => vec![2, 2, 1],
                };
                let d = if case == 2 {
                    f.new_dataset::<u32>().shape(shape).create("bpMatrix_1")?
                } else {
                    f.new_dataset::<u64>().shape(shape).create("bpMatrix_1")?
                };
                if case == 6 {
                    d.new_attr_builder()
                        .with_data(&ndarray::arr2(&[[0u32, 0], [25, 500]]))
                        .create("dnbInfo")?;
                    d.write_raw(&[1u64, 0, 0, 0])?;
                } else {
                    d.new_attr_builder()
                        .with_data(&[0u32, 0, 25, 500])
                        .create("dnbInfo")?;
                }
                if case == 3 {
                    f.new_dataset::<u64>()
                        .shape([2, 2, 1])
                        .create("bpMatrix_2")?;
                }
                if case == 4 {
                    d.write_raw(&[1u64 << 50, 0, 0, 0])?;
                }
                // case 5 is a supported shape with no CID entries.
            }
            assert!(SpatialLayout::stereo_seq(path, 1).is_err(), "case {case}");
        }
        Ok(())
    }
}
