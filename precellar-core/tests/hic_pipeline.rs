#![cfg(feature = "hic")]
use precellar_core::hic::{run, HicRunConfig};
use serde_json::json;

fn fixture() -> (tempfile::TempDir, serde_json::Value) {
    let dir = tempfile::tempdir().unwrap();
    let mut state = 0x12345678u32;
    let reference: Vec<u8> = (0..6000)
        .map(|_| {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            b"ACGT"[((state >> 16) & 3) as usize]
        })
        .collect();
    std::fs::write(
        dir.path().join("ref.fa"),
        format!(">chr1\n{}\n", String::from_utf8_lossy(&reference)),
    )
    .unwrap();
    for (file, start) in [("r1.fq", 1000), ("r2.fq", 4000)] {
        let seq = String::from_utf8_lossy(&reference[start..start + 150]);
        let text: String = ["a", "b"]
            .into_iter()
            .map(|id| format!("@{id}\n{seq}\n+\n{}\n", "I".repeat(150)))
            .collect();
        std::fs::write(dir.path().join(file), text).unwrap();
    }
    let config = json!({
        "input": {"kind":"fastq", "r1":[dir.path().join("r1.fq")], "r2":[dir.path().join("r2.fq")]},
        "reference":{"path":dir.path().join("ref.fa"),"aligner":"minimap2-sr"},
        "output":{"pairs":dir.path().join("contacts.pairs")},
        "threads":1,
        "hic":{"stitch":false,"min_frag_len":20,"batch_size":1,"sort_run_records":1,"dedup_radius":3}
    });
    (dir, config)
}

#[test]
fn bulk_pipeline_deduplicates_across_batches_and_repeats() {
    let (dir, mut config) = fixture();
    let report = run(serde_json::from_value::<HicRunConfig>(config.clone()).unwrap()).unwrap();
    assert_eq!(report.molecules, 2);
    assert_eq!(report.contacts, 2);
    assert_eq!(report.duplicates, 1);
    let output = std::fs::read_to_string(dir.path().join("contacts.pairs")).unwrap();
    let records: Vec<_> = output.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(records.len(), 2);
    assert!(records.iter().any(|r| r.split('\t').nth(7) == Some("DD")));
    config["output"]["pairs"] = json!(dir.path().join("repeat.pairs"));
    config["hic"]["batch_size"] = json!(100);
    config["hic"]["sort_run_records"] = json!(100);
    run(serde_json::from_value(config).unwrap()).unwrap();
    assert_eq!(
        output,
        std::fs::read_to_string(dir.path().join("repeat.pairs")).unwrap()
    );
}

#[test]
fn mismatched_mates_leave_existing_output_intact() {
    let (dir, config) = fixture();
    std::fs::write(dir.path().join("r2.fq"), "@other\nACGT\n+\nIIII\n").unwrap();
    std::fs::write(dir.path().join("contacts.pairs"), "existing").unwrap();
    let error = run(serde_json::from_value(config).unwrap()).unwrap_err();
    assert!(error.to_string().contains("mate"), "{error:#}");
    assert_eq!(
        std::fs::read_to_string(dir.path().join("contacts.pairs")).unwrap(),
        "existing"
    );
}

#[test]
fn unknown_config_and_zero_resources_are_rejected() {
    let (_, mut config) = fixture();
    config["hic"]["typo"] = json!(true);
    assert!(serde_json::from_value::<HicRunConfig>(config.clone()).is_err());
    config["hic"].as_object_mut().unwrap().remove("typo");
    config["threads"] = json!(0);
    assert!(run(serde_json::from_value(config).unwrap()).is_err());
}

#[test]
fn cancellation_and_component_limit_preserve_existing_output() {
    let (dir, mut config) = fixture();
    std::fs::write(dir.path().join("contacts.pairs"), "existing").unwrap();
    let mut calls = 0;
    let error = precellar_core::hic::run_with_check(
        serde_json::from_value(config.clone()).unwrap(),
        &mut || {
            calls += 1;
            anyhow::ensure!(calls < 3, "cancelled by caller");
            Ok(())
        },
    )
    .unwrap_err();
    assert!(error.to_string().contains("cancelled"));
    config["hic"]["max_component_records"] = json!(1);
    assert!(run(serde_json::from_value(config).unwrap())
        .unwrap_err()
        .to_string()
        .contains("max_component_records"));
    assert_eq!(
        std::fs::read_to_string(dir.path().join("contacts.pairs")).unwrap(),
        "existing"
    );
}

#[test]
fn multi_pass_merge_preserves_records_and_duplicate_parent() {
    let (dir, mut config) = fixture();
    for name in ["r1.fq", "r2.fq"] {
        let original = std::fs::read_to_string(dir.path().join(name)).unwrap();
        let lines: Vec<_> = original.lines().collect();
        let text: String = (0..130)
            .map(|i| format!("@read-{i:03}\n{}\n+\n{}\n", lines[1], lines[3]))
            .collect();
        std::fs::write(dir.path().join(name), text).unwrap();
    }
    config["hic"]["batch_size"] = json!(130);
    let report = run(serde_json::from_value(config).unwrap()).unwrap();
    assert_eq!((report.contacts, report.duplicates), (130, 129));
    let output = std::fs::read_to_string(dir.path().join("contacts.pairs")).unwrap();
    for line in output.lines().filter(|l| !l.starts_with('#')) {
        let fields: Vec<_> = line.split('\t').collect();
        if fields[7] == "DD" {
            assert_eq!(fields[14], "read-000");
        }
    }
}

#[test]
fn seqspec_cells_remain_separate_through_sort_and_dedup() {
    let (dir, mut config) = fixture();
    let mut sequences = Vec::new();
    for name in ["r1.fq", "r2.fq"] {
        let text = std::fs::read_to_string(dir.path().join(name)).unwrap();
        sequences.push(text.lines().nth(1).unwrap().to_owned());
    }
    for (side, name) in ["r1.fq", "r2.fq"].into_iter().enumerate() {
        let text: String = ["AAAA", "AAAA", "CCCC"]
            .into_iter()
            .enumerate()
            .map(|(i, bc)| {
                let seq = format!("{}{}", if side == 0 { bc } else { "" }, sequences[side]);
                format!("@read-{i}\n{seq}\n+\n{}\n", "I".repeat(seq.len()))
            })
            .collect();
        std::fs::write(dir.path().join(name), text).unwrap();
    }
    let region = |id: &str, kind: &str, sequence: &str| {
        json!({
            "region_id":id, "region_type":kind, "name":id,
            "sequence_type":if kind == "truseq_read1" || kind == "truseq_read2" { "fixed" } else { "random" },
            "sequence":sequence, "min_len":sequence.len(), "max_len":sequence.len(),
            "onlist":null, "regions":null
        })
    };
    let definition = json!({
        "seqspec_version":"0.3.0", "assay_id":"hic-test", "name":"hic-test",
        "doi":"none", "date":"none", "description":"synthetic cell isolation fixture",
        "modalities":["dna"], "lib_struct":"synthetic", "library_protocol":"synthetic",
        "library_kit":"synthetic", "sequence_protocol":"synthetic", "sequence_kit":"synthetic",
        "sequence_spec":[
            {"read_id":"R1","name":"R1","modality":"dna","primer_id":"p1","min_len":154,"max_len":154,"strand":"pos"},
            {"read_id":"R2","name":"R2","modality":"dna","primer_id":"p2","min_len":150,"max_len":150,"strand":"neg"}
        ],
        "library_spec":[{"region_id":"dna","region_type":"dna","name":"DNA",
            "sequence_type":"joined","sequence":"N".repeat(312),"min_len":312,"max_len":312,"onlist":null,
            "regions":[region("p1","truseq_read1","AAAA"), region("barcode","barcode","NNNN"),
                region("g1","gdna",&"N".repeat(150)),region("g2","gdna",&"N".repeat(150)),
                region("p2","truseq_read2","TTTT")]}]
    });
    let mut assay: seqspec::Assay = serde_json::from_value(definition).unwrap();
    for (id, name) in [("R1", "r1.fq"), ("R2", "r2.fq")] {
        assay.sequence_spec.get_mut(id).unwrap().files = Some(vec![seqspec::File::from_fastq(
            dir.path().join(name),
            false,
        )
        .unwrap()]);
    }
    let path = dir.path().join("assay.json");
    std::fs::write(&path, serde_json::to_vec(&assay).unwrap()).unwrap();
    config["input"] = json!({"kind":"seqspec","path":path,"modality":"dna","correct_barcodes":false,"sample":"sample-A"});
    let report = run(serde_json::from_value(config.clone()).unwrap()).unwrap();
    assert_eq!((report.contacts, report.duplicates), (3, 1));
    let output = std::fs::read_to_string(dir.path().join("contacts.pairs")).unwrap();
    let rows: Vec<_> = output
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .collect();
    assert_eq!(rows.iter().filter(|r| r[10] == "AAAA").count(), 2);
    assert_eq!(
        rows.iter()
            .filter(|r| r[10] == "CCCC" && r[7] == "UU")
            .count(),
        1
    );
    assert!(rows
        .iter()
        .all(|r| r[11] == "sample-A" && r[10] == r[15] && r[16] == "IIII"));
    let original = std::fs::read(dir.path().join("r1.fq")).unwrap();
    config["output"]["pairs"] = json!(dir.path().join("r1.fq"));
    assert!(run(serde_json::from_value(config).unwrap()).is_err());
    assert_eq!(std::fs::read(dir.path().join("r1.fq")).unwrap(), original);
}

#[test]
fn restriction_fragment_classification_uses_the_shared_core() {
    let (dir, mut config) = fixture();
    let bed = dir.path().join("fragments.bed");
    std::fs::write(&bed, "chr1\t0\t2000\nchr1\t2000\t3000\nchr1\t3000\t6000\n").unwrap();
    config["reference"]["fragments_bed"] = json!(bed);
    let report = run(serde_json::from_value(config).unwrap()).unwrap();
    assert_eq!(report.hic_types.get("VI"), Some(&2));
    let output = std::fs::read_to_string(dir.path().join("contacts.pairs")).unwrap();
    assert!(output
        .lines()
        .filter(|l| !l.starts_with('#'))
        .all(|l| l.ends_with("\tVI\t0\t2")));
}

#[test]
fn long_read_chimera_keeps_contacts_and_original_suffix() {
    let (dir, mut config) = fixture();
    let reference = std::fs::read_to_string(dir.path().join("ref.fa")).unwrap();
    let reference = reference.lines().nth(1).unwrap();
    let sequence = format!("{}{}", &reference[1000..1600], &reference[4000..4600]);
    std::fs::write(
        dir.path().join("r1.fq"),
        format!(
            "@chimera/1\n{sequence}\n+\n{}\n",
            "I".repeat(sequence.len())
        ),
    )
    .unwrap();
    config["input"].as_object_mut().unwrap().remove("r2");
    config["reference"]["aligner"] = json!("minimap2-ont");
    config["hic"]["parse_mode"] = json!("walk-sequential");
    let report = run(serde_json::from_value(config).unwrap()).unwrap();
    assert!(report.contacts > 0);
    let output = std::fs::read_to_string(dir.path().join("contacts.pairs")).unwrap();
    let rows: Vec<_> = output.lines().filter(|l| !l.starts_with('#')).collect();
    assert!(
        rows.iter().any(|r| r.split('\t').nth(7) == Some("UU")),
        "{output}"
    );
    assert!(rows
        .iter()
        .all(|r| r.split('\t').next() == Some("chimera/1")));
}

#[test]
fn compressed_fastq_uses_shared_input_handling() {
    use std::io::Write;
    let (dir, mut config) = fixture();
    for (field, name) in [("r1", "r1.fq"), ("r2", "r2.fq")] {
        let mut gzip = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        gzip.write_all(&std::fs::read(dir.path().join(name)).unwrap())
            .unwrap();
        let path = dir.path().join(format!("{name}.gz"));
        std::fs::write(&path, gzip.finish().unwrap()).unwrap();
        config["input"][field] = json!([path]);
    }
    let report = run(serde_json::from_value(config).unwrap()).unwrap();
    assert_eq!((report.contacts, report.duplicates), (2, 1));
}

#[test]
#[cfg(feature = "hic-stitch")]
fn stitched_ligation_is_cut_before_alignment() {
    let (dir, mut config) = fixture();
    let reference = std::fs::read_to_string(dir.path().join("ref.fa")).unwrap();
    let reference = reference.lines().nth(1).unwrap();
    let molecule = format!(
        "{}GATCGATC{}",
        &reference[1000..1150],
        &reference[4000..4150]
    );
    let r1 = &molecule.as_bytes()[..200];
    let r2: Vec<u8> = molecule.as_bytes()[108..]
        .iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            _ => unreachable!(),
        })
        .collect();
    for (name, sequence) in [("r1.fq", r1), ("r2.fq", r2.as_slice())] {
        std::fs::write(
            dir.path().join(name),
            format!(
                "@ligation\n{}\n+\n{}\n",
                String::from_utf8_lossy(sequence),
                "I".repeat(sequence.len())
            ),
        )
        .unwrap();
    }
    config["hic"]["stitch"] = json!(true);
    config["hic"]["cut"] = json!(true);
    config["hic"]["enzymes"] = json!(["^GATC"]);
    let report = run(serde_json::from_value(config).unwrap()).unwrap();
    assert_eq!(report.fragments, 2);
    assert_eq!(report.contacts, 1);
    assert_eq!(report.pair_types.get("UU"), Some(&1));
}
