use super::{
    config::{HicRunConfig, RunReport},
    sort::{Contact, Sorter},
};
use anyhow::{ensure, Result};
use hic_tailor_core::dedup::{dedup_block_generic, DedupMethod, DedupWorkspace};
use noodles_sam::Header;
use std::{
    io::{BufWriter, Write},
    path::Path,
    str::FromStr,
};

pub(super) fn write(
    sorted: Sorter,
    config: &HicRunConfig,
    header: &Header,
    report: &mut RunReport,
    check: &mut dyn FnMut() -> Result<()>,
) -> Result<()> {
    let parent = config
        .output
        .pairs
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let mut staged = tempfile::NamedTempFile::new_in(parent)?;
    {
        let mut writer = BufWriter::new(staged.as_file_mut());
        writeln!(writer, "## pairs format v1.0.0")?;
        writeln!(writer, "#shape: upper triangle")?;
        for (name, reference) in header.reference_sequences() {
            writeln!(writer, "#chromsize: {name} {}", reference.length())?;
        }
        writeln!(writer, "#columns: readID chr1 pos1 chr2 pos2 strand1 strand2 pair_type mapq1 mapq2 cell_barcode sample umi flags parent_readID raw_barcode raw_barcode_quality walk_pair_index walk_pair_type hic_type frag1_id frag2_id")?;
        let method = DedupMethod::from_str(&config.hic.dedup_method).map_err(anyhow::Error::msg)?;
        let mut workspace = DedupWorkspace::new();
        let mut pending: Vec<Contact> = Vec::new();
        for (i, contact) in sorted.finish()?.enumerate() {
            if i % 4096 == 0 {
                check()?;
            }
            let contact = contact?;
            if !config.hic.dedup || !matches!(contact.pair.pair_type.as_ref(), "UU" | "UR") {
                flush(
                    &mut pending,
                    method,
                    &mut workspace,
                    &mut writer,
                    config,
                    report,
                )?;
                emit(contact, &mut writer, config, report)?;
                continue;
            }
            if pending.last().is_some_and(|prev| {
                !prev.same_group(&contact)
                    || contact.pair.pos1.saturating_sub(prev.pair.pos1)
                        > config.hic.dedup_radius as usize
            }) {
                flush(
                    &mut pending,
                    method,
                    &mut workspace,
                    &mut writer,
                    config,
                    report,
                )?;
            }
            ensure!(
                pending.len() < config.hic.max_component_records,
                "dedup component exceeded max_component_records; increase the limit"
            );
            pending.push(contact);
        }
        flush(
            &mut pending,
            method,
            &mut workspace,
            &mut writer,
            config,
            report,
        )?;
        writer.flush()?;
    }
    staged.as_file().sync_all()?;
    check()?;
    staged.persist(&config.output.pairs).map_err(|e| e.error)?;
    Ok(())
}

fn flush(
    records: &mut Vec<Contact>,
    method: DedupMethod,
    ws: &mut DedupWorkspace,
    writer: &mut impl Write,
    config: &HicRunConfig,
    report: &mut RunReport,
) -> Result<()> {
    dedup_block_generic(records, config.hic.dedup_radius, method, ws);
    for record in records.drain(..) {
        emit(record, writer, config, report)?;
    }
    Ok(())
}

fn emit(
    contact: Contact,
    writer: &mut impl Write,
    config: &HicRunConfig,
    report: &mut RunReport,
) -> Result<()> {
    let pair = &contact.pair;
    report.contacts += 1;
    let duplicate = pair.flags & (1 << 4) != 0;
    report.duplicates += u64::from(duplicate);
    *report
        .pair_types
        .entry(pair.pair_type.to_string())
        .or_default() += 1;
    if let Some(kind) = &pair.hic_type {
        *report.hic_types.entry(kind.to_string()).or_default() += 1;
    }
    if config.output.unique_only && duplicate {
        return Ok(());
    }
    writer.write_all(&pair.read_id)?;
    write!(
        writer,
        "\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        pair.chr1,
        pair.pos1,
        pair.chr2,
        pair.pos2,
        pair.strand1,
        pair.strand2,
        pair.pair_type,
        pair.mapq1,
        pair.mapq2
    )?;
    for bytes in [
        pair.cell_barcode.as_deref(),
        contact.sample.as_deref().map(str::as_bytes),
        contact.umi.as_deref(),
    ] {
        field(writer, bytes)?;
    }
    write!(writer, "\t{}", pair.flags)?;
    field(writer, pair.parent_read_id.as_ref().map(|s| s.as_slice()))?;
    field(writer, contact.raw_barcode.as_deref())?;
    field(writer, contact.raw_barcode_quality.as_deref())?;
    match pair.walk_pair_index {
        Some(i) => write!(writer, "\t{i}")?,
        None => writer.write_all(b"\t.")?,
    }
    field(writer, pair.walk_pair_type.as_deref().map(str::as_bytes))?;
    field(writer, pair.hic_type.as_deref().map(str::as_bytes))?;
    for id in [pair.frag_id1, pair.frag_id2] {
        match id {
            Some(id) => write!(writer, "\t{id}")?,
            None => writer.write_all(b"\t.")?,
        }
    }
    writer.write_all(b"\n")?;
    report.written += 1;
    Ok(())
}
fn field(writer: &mut impl Write, bytes: Option<&[u8]>) -> Result<()> {
    writer.write_all(b"\t")?;
    let bytes = bytes.unwrap_or(b".");
    ensure!(
        !bytes.iter().any(|b| b"\t\r\n".contains(b)),
        "pairs field contains a delimiter"
    );
    writer.write_all(bytes)?;
    Ok(())
}
