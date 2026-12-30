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

/// Preserve an observable terminal run plus eight flanking bases for a tail-aware assay.
/// Use raw target coordinates so that barcode and linker bases cannot extend the run.
pub fn tail_padding(seq: &[u8], window: usize, left: usize, right: usize) -> (usize, usize) {
    let extend = |n: usize, clip: usize| {
        if n >= 8 && n + 8 <= seq.len() {
            clip.max((n + 8).saturating_sub(window))
        } else {
            clip
        }
    };
    (
        extend(seq.iter().take_while(|&&x| x == b'T').count(), left),
        extend(seq.iter().rev().take_while(|&&x| x == b'A').count(), right),
    )
}

#[cfg(test)]
mod tail_tests {
    use super::*;
    #[test]
    fn capture_tail_only_when_an_anchor_can_be_retained() {
        let seq = [vec![b'C'; 33], vec![b'A'; 57]].concat();
        assert_eq!(tail_padding(&seq, 32, 0, 0), (0, 33));
        assert_eq!(tail_padding(&seq, 32, 0, 45), (0, 45));
        let reverse = [vec![b'T'; 57], vec![b'G'; 33]].concat();
        assert_eq!(tail_padding(&reverse, 32, 0, 0), (33, 0));
        assert_eq!(tail_padding(&[b'A'; 90], 32, 0, 0), (0, 0));
        assert_eq!(tail_padding(b"GCGCGCGCGCGAAAA", 8, 0, 0), (0, 0));
    }
}
