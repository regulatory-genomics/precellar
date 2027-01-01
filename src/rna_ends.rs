use anyhow::{ensure, Context, Result};
use precellar::ucf::{
    end_sort::{pack, EndSort},
    rna_ends::{ranges, tail_padding, Capture},
    sc_rna::ScRnaDisposition,
};
use rayon::prelude::*;
use ucf_rna::ends::{EndEvidence, PhysicalRead, Window};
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
    let mut reads = Vec::with_capacity(c.reads.len());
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
        let intervals = ranges(len, t, n, l, h);
        let mut windows = Vec::with_capacity(intervals.len());
        for w in intervals {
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

pub type Pending = (ScRnaDisposition, std::sync::Arc<Capture>, bool, bool);
// Dictionary insertion and both ordinal streams stay in producer order.
pub fn consume(
    batch: &mut Vec<Pending>,
    window: usize,
    tail: bool,
    sorter: &mut EndSort,
    writer: &mut ucf_rna::ends::Writer,
) -> Result<()> {
    let converted = precellar::threads::run(|| {
        batch
            .par_drain(..)
            .with_min_len(128)
            .map(|(d, c, slot, md)| -> Result<_> {
                match d {
                    ScRnaDisposition::Stored(row) => {
                        let ev = observation(
                            &c,
                            slot,
                            window,
                            tail,
                            &row.cigar,
                            row.flags & 16 != 0,
                            md,
                        )?;
                        Ok(Ok((row, pack(&ev)?)))
                    }
                    rejected => {
                        let mut ev = observation(&c, slot, window, tail, &[], false, md)?;
                        ev.reason = Some(format!("{rejected:?}"));
                        Ok(Err(ev))
                    }
                }
            })
            .collect::<Result<Vec<_>>>()
    })?;
    for item in converted {
        match item {
            Ok((row, bytes)) => sorter.push_packed(row, bytes)?,
            Err(ev) => writer.push(ev)?,
        }
    }
    Ok(())
}
