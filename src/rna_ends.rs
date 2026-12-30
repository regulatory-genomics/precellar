use anyhow::{ensure, Context, Result};
use precellar::ucf::rna_ends::{ranges, tail_padding, Capture};
use std::io::{Read, Seek, SeekFrom, Write};
use ucf_rna::ends::{EndEvidence, PhysicalRead, Window};
/// Store only offsets during the external sort. The spool is unlinked on drop.
pub struct Spool(std::fs::File);
impl Spool {
    pub fn new(dir: Option<&std::path::Path>) -> Result<Self> {
        Ok(Self(match dir {
            Some(dir) => tempfile::tempfile_in(dir)?,
            None => tempfile::tempfile()?,
        }))
    }
    pub fn put(&mut self, ev: &EndEvidence) -> Result<u64> {
        let pos = self.0.stream_position()?;
        let v = serde_json::to_vec(ev)?;
        self.0.write_all(&(v.len() as u64).to_le_bytes())?;
        self.0.write_all(&v)?;
        Ok(pos)
    }
    pub fn get(&mut self, pos: u64) -> Result<EndEvidence> {
        self.0.seek(SeekFrom::Start(pos))?;
        let mut n = [0; 8];
        self.0.read_exact(&mut n)?;
        let n = u64::from_le_bytes(n);
        ensure!(n <= 128 << 20, "bad end spool length");
        let mut bytes = vec![0; n as usize];
        self.0.read_exact(&mut bytes)?;
        Ok(serde_json::from_slice(&bytes)?)
    }
}
pub fn observation(
    c: &Capture,
    slot: bool,
    n: usize,
    tail_anchor: bool,
    cigar: &[(u32, u8)],
    rev: bool,
    md: bool,
) -> Result<EndEvidence> {
    let physical = c
        .reads
        .iter()
        .find(|r| r.target.is_some() && r.reverse_slot == slot)
        .context("physical target slot mismatch")?
        .id
        .clone();
    let run = |ops: &mut dyn Iterator<Item = &(u32, u8)>| {
        ops.take_while(|x| matches!(x.1, 1 | 4 | 5))
            .map(|x| x.0 as usize)
            .sum::<usize>()
    };
    let mut left = run(&mut cigar.iter());
    let mut right = run(&mut cigar.iter().rev());
    if rev {
        std::mem::swap(&mut left, &mut right);
    }
    let mut reads = vec![];
    for r in &c.reads {
        let len = r.seq.len();
        ensure!(
            len == r.qual.len() && r.qual.iter().all(|q| (33..=126).contains(q)),
            "invalid FASTQ qualities"
        );
        let t = r.target.clone().unwrap_or(0..len);
        ensure!(t.start <= t.end && t.end <= len, "invalid segment");
        let (l, h) = if r.id == physical {
            if tail_anchor {
                tail_padding(&r.seq[t.clone()], n, left, right)
            } else {
                (left, right)
            }
        } else {
            (0, 0)
        };
        let mut windows = vec![];
        for w in ranges(len, t, n, l, h) {
            windows.push(Window {
                start: w.start,
                bases: std::str::from_utf8(&r.seq[w.clone()])?.to_owned(),
                phred: r.qual[w].iter().map(|q| q - 33).collect(),
            });
        }
        reads.push(PhysicalRead {
            id: r.id.clone(),
            raw_len: len,
            target: r.target.clone(),
            reverse_slot: r.reverse_slot,
            windows,
        });
    }
    Ok(EndEvidence {
        fragment: c.fragment,
        name: c.name.clone(),
        physical,
        reads,
        reason: None,
        md,
    })
}
