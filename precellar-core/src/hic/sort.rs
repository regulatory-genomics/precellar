use anyhow::{ensure, Result};
use hic_tailor_core::{dedup::GeometricDedupRecord, ContactPair};
use serde::{Deserialize, Serialize};
use std::{
    cmp::{Ordering, Reverse},
    collections::BinaryHeap,
    fs::File,
    io::{BufRead, BufReader, BufWriter, Read, Write},
    path::PathBuf,
};

#[derive(Clone, Debug, Serialize, Deserialize)]
pub(super) struct Contact {
    pub pair: ContactPair,
    pub sample: Option<String>,
    pub umi: Option<Vec<u8>>,
    pub raw_barcode: Option<Vec<u8>>,
    pub raw_barcode_quality: Option<Vec<u8>>,
}

impl Contact {
    fn partition(
        &self,
    ) -> (
        Option<&str>,
        Option<&[u8]>,
        Option<&[u8]>,
        &str,
        &str,
        char,
        char,
        &str,
    ) {
        (
            self.sample.as_deref(),
            self.pair.cell_barcode.as_deref(),
            self.umi.as_deref(),
            &self.pair.chr1,
            &self.pair.chr2,
            self.pair.strand1,
            self.pair.strand2,
            &self.pair.pair_type,
        )
    }
    pub fn same_group(&self, other: &Self) -> bool {
        self.partition() == other.partition()
    }
}
impl PartialEq for Contact {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Contact {}
impl PartialOrd for Contact {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Contact {
    fn cmp(&self, other: &Self) -> Ordering {
        self.partition()
            .cmp(&other.partition())
            .then(self.pair.pos1.cmp(&other.pair.pos1))
            .then(self.pair.pos2.cmp(&other.pair.pos2))
            .then(self.pair.read_id.cmp(&other.pair.read_id))
            .then(self.pair.walk_pair_index.cmp(&other.pair.walk_pair_index))
    }
}

impl GeometricDedupRecord for Contact {
    fn pos1(&self) -> u32 {
        self.pair.pos1 as u32
    }
    fn pos2(&self) -> u32 {
        self.pair.pos2 as u32
    }
    // Each caller-provided component already has one chromosome pair.
    fn c1_id(&self) -> u32 {
        0
    }
    fn c2_id(&self) -> u32 {
        0
    }
    fn same_partition(&self, other: &Self) -> bool {
        self.same_group(other)
    }
    fn mark_pcr_dup(&mut self) {
        self.pair.flags |= 1 << 4;
        self.pair.pair_type = "DD".into();
    }
    fn mark_duplicate_of(&mut self, parent: &Self) {
        self.pair.parent_read_id = Some(parent.pair.read_id.clone());
        self.mark_pcr_dup();
    }
    fn is_pcr_dup(&self) -> bool {
        self.pair.flags & (1 << 4) != 0
    }
}

pub(super) struct Sorter {
    dir: tempfile::TempDir,
    runs: Vec<PathBuf>,
    buffer: Vec<Contact>,
    limit: usize,
    sequence: u64,
}

impl Sorter {
    pub fn new(limit: usize) -> Result<Self> {
        Ok(Self {
            dir: tempfile::tempdir()?,
            runs: vec![],
            buffer: vec![],
            limit,
            sequence: 0,
        })
    }
    pub fn push(&mut self, record: Contact) -> Result<()> {
        ensure!(
            u32::try_from(record.pair.pos1).is_ok() && u32::try_from(record.pair.pos2).is_ok(),
            "contact exceeds u32 coordinate range"
        );
        self.buffer.push(record);
        if self.buffer.len() >= self.limit {
            self.spill()?;
        }
        Ok(())
    }
    fn path(&mut self) -> PathBuf {
        let path = self.dir.path().join(format!("run-{}.jsonl", self.sequence));
        self.sequence += 1;
        path
    }
    fn spill(&mut self) -> Result<()> {
        if self.buffer.is_empty() {
            return Ok(());
        }
        self.buffer.sort();
        let path = self.path();
        let mut writer = BufWriter::new(File::create(&path)?);
        for contact in self.buffer.drain(..) {
            write_record(&mut writer, &contact)?;
        }
        writer.flush()?;
        self.runs.push(path);
        Ok(())
    }
    pub fn finish(mut self) -> Result<Merge> {
        self.spill()?;
        // Limit open files and heap size even when tiny runs force many spills.
        while self.runs.len() > 64 {
            let mut next = Vec::new();
            let runs = std::mem::take(&mut self.runs);
            for chunk in runs.chunks(64) {
                let path = self.path();
                let mut writer = BufWriter::new(File::create(&path)?);
                for contact in Merge::new(chunk, None)? {
                    write_record(&mut writer, &contact?)?;
                }
                writer.flush()?;
                next.push(path);
                for old in chunk {
                    std::fs::remove_file(old)?;
                }
            }
            self.runs = next;
        }
        Merge::new(&self.runs, Some(self.dir))
    }
}

fn write_record(writer: &mut impl Write, contact: &Contact) -> Result<()> {
    serde_json::to_writer(&mut *writer, contact)?;
    writer.write_all(b"\n")?;
    Ok(())
}

pub(super) struct Merge {
    readers: Vec<BufReader<File>>,
    heap: BinaryHeap<Reverse<(Contact, usize)>>,
    _directory: Option<tempfile::TempDir>,
}
impl Merge {
    fn new(paths: &[PathBuf], directory: Option<tempfile::TempDir>) -> Result<Self> {
        let mut result = Self {
            readers: paths
                .iter()
                .map(|p| Ok(BufReader::new(File::open(p)?)))
                .collect::<Result<_>>()?,
            heap: BinaryHeap::new(),
            _directory: directory,
        };
        for (i, reader) in result.readers.iter_mut().enumerate() {
            if let Some(record) = read_record(reader)? {
                result.heap.push(Reverse((record, i)));
            }
        }
        Ok(result)
    }
}
impl Iterator for Merge {
    type Item = Result<Contact>;
    fn next(&mut self) -> Option<Self::Item> {
        let Reverse((contact, i)) = self.heap.pop()?;
        match read_record(&mut self.readers[i]) {
            Ok(Some(record)) => {
                self.heap.push(Reverse((record, i)));
            }
            Ok(None) => {}
            Err(e) => return Some(Err(e)),
        }
        Some(Ok(contact))
    }
}
fn read_record(reader: &mut BufReader<File>) -> Result<Option<Contact>> {
    let mut line = Vec::new();
    const MAX_RECORD_BYTES: u64 = 64 * 1024 * 1024;
    if reader
        .take(MAX_RECORD_BYTES + 1)
        .read_until(b'\n', &mut line)?
        == 0
    {
        return Ok(None);
    }
    ensure!(
        line.len() as u64 <= MAX_RECORD_BYTES && line.last() == Some(&b'\n'),
        "invalid or oversized sort record"
    );
    Ok(Some(serde_json::from_slice(&line)?))
}
