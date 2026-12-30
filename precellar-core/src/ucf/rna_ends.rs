//! Physical read identity and raw FASTQ windows, before any biological interpretation.
use std::ops::Range;
#[derive(Clone, Debug)]
pub struct Raw {
    pub id: String,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    pub target: Option<Range<usize>>,
    pub reverse_slot: bool,
}
#[derive(Clone, Debug)]
pub struct Capture {
    pub fragment: u64,
    pub name: String,
    pub reads: Vec<Raw>,
}
pub fn ranges(
    len: usize,
    t: Range<usize>,
    n: usize,
    left: usize,
    right: usize,
) -> Vec<Range<usize>> {
    let a = t.start.saturating_sub(n)..t.start.saturating_add(n).saturating_add(left).min(len);
    let b = t.end.saturating_sub(n.saturating_add(right))..t.end.saturating_add(n).min(len);
    if a.end >= b.start {
        vec![a.start.min(b.start)..a.end.max(b.end)]
    } else {
        vec![a, b]
    }
}
