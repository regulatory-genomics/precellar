use precellar_core::ucf::{end_sort::EndSort, sc_rna::ScRnaRow};
use ucf_rna::ends::EndEvidence;
fn row(i: u32) -> ScRnaRow {
    ScRnaRow {
        end_offset: None,
        chrom_id: 1,
        start: i % 3,
        mate_chrom_id: None,
        mate_start: None,
        template_length: 0,
        flags: 0,
        nh: 1,
        mapq: 60,
        cell_id: 2,
        umi_id: 7,
        reference_span: 10,
        block_count: 1,
        cigar: vec![(10, 0)],
        events: vec![],
        missing_md: false,
    }
}
#[test]
fn merge_ties_and_cleanup() {
    let t = tempfile::tempdir().unwrap();
    for memory in [false, true] {
        let mut s = EndSort::new(Some(t.path()), memory, 128, 2, 100, 16).unwrap();
        for i in 0..155 {
            s.push(
                row(i),
                EndEvidence {
                    fragment: i as u64,
                    name: "a".into(),
                    ..Default::default()
                },
            )
            .unwrap();
        }
        let (merged, m) = s.finish().unwrap();
        if !memory {
            assert!(m.passes > 0);
            assert!(m.scratch_peak_bytes > 0);
        } else {
            assert_eq!(m.scratch_peak_bytes, 0);
        }
        let mut expected: Vec<_> = (0..155).collect();
        expected.sort_by_key(|i| i % 3);
        let found: Vec<_> = merged
            .map(|x| {
                let (r, e) = x.unwrap();
                assert_eq!(r.start, e.fragment as u32 % 3);
                e.fragment
            })
            .collect();
        assert_eq!(expected, found);
        assert_eq!(t.path().read_dir().unwrap().count(), 0);
    }
}
#[test]
fn invalid_budget_and_cancel() {
    let t = tempfile::tempdir().unwrap();
    assert!(EndSort::new(Some(t.path()), false, 0, 2, 1, 1).is_err());
    let mut s = EndSort::new(Some(t.path()), false, 128, 1, 1, 1).unwrap();
    s.push(row(0), EndEvidence::default()).unwrap();
    drop(s);
    assert_eq!(t.path().read_dir().unwrap().count(), 0);
}

#[test]
fn packed_merge_preserves_variable_views_and_rejects_invalid_quality() {
    use ucf_rna::ends::{PhysicalRead, Window};
    let dir = tempfile::tempdir().unwrap();
    let mut sorter = EndSort::new(Some(dir.path()), false, 64, 3, 100, 16).unwrap();
    let mut expected = vec![];
    for i in 0..1900u32 {
        let ev = EndEvidence {
            fragment: (i / 2) as u64,
            name: format!("read-µ{}", i / 2),
            physical: "test".into(),
            md: i % 2 != 0,
            reads: vec![PhysicalRead {
                id: "test".into(),
                target: Some(4..148),
                raw_len: 150,
                reverse_slot: i % 2 == 1,
                windows: vec![Window {
                    start: (i % 3) as usize,
                    bases: "NaCgt".into(),
                    phred: vec![0, 2, 28, 34, 93],
                }],
            }],
            reason: None,
        };
        sorter.push(row(i), ev.clone()).unwrap();
        expected.push((row(i), ev));
    }
    let (it, stats) = sorter.finish().unwrap();
    assert!(stats.passes >= 2);
    assert!(stats.intermediate_rows > 0);
    assert!(stats.spill_ns > 0);
    expected.sort_by_key(|x| x.0.start);
    assert_eq!(it.collect::<anyhow::Result<Vec<_>>>().unwrap(), expected);
    let mut sorter = EndSort::new(Some(dir.path()), false, 64, 2, 100, 16).unwrap();
    let (row, mut ev) = expected.pop().unwrap();
    ev.reads[0].windows[0].phred[0] = 94;
    assert!(sorter.push(row, ev).is_err());
}

#[test]
fn merge_only_enough_runs_to_fit_last_pass() {
    let dir = tempfile::tempdir().unwrap();
    let mut sorter = EndSort::new(Some(dir.path()), false, 64, 1, 100, 16).unwrap();
    for i in 0..17 {
        sorter
            .push(
                row(i),
                EndEvidence {
                    fragment: i as u64,
                    ..Default::default()
                },
            )
            .unwrap();
    }
    let (it, stats) = sorter.finish().unwrap();
    assert_eq!(stats.fan_in, 16);
    assert_eq!(stats.intermediate_rows, 2);
    let found = it.map(|v| v.unwrap().1.fragment).collect::<Vec<_>>();
    let mut expected: Vec<u64> = (0..17).collect();
    expected.sort_by_key(|i| i % 3);
    assert_eq!(found, expected);
}
