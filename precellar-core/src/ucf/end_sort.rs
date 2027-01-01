//! Spill coordinate-sorted frames, carrying each observation alongside its row.
//! Only a bounded number of run readers are open, even with tiny batches.
use super::{
    prepare_temp_dir,
    sc_rna::{v2_key, RnaEvent, ScRnaRow},
};
use anyhow::{ensure, Context, Result};
use rayon::prelude::*;
use std::{
    collections::BTreeMap,
    fs::File,
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};
use tempfile::{NamedTempFile, TempDir, TempPath};
use ucf_rna::ends::{EndEvidence, PhysicalRead, Window};

type Pair = (ScRnaRow, Vec<u8>);
/// Only observations validated by `pack` may enter the sorter.
pub struct Packed(Vec<u8>);
// Private row payload. Only the final consumer needs to allocate physical reads.
// Outer frames protect lengths and data together with a CRC.
fn num(dst: &mut Vec<u8>, n: usize) -> Result<()> {
    dst.extend_from_slice(&u32::try_from(n)?.to_le_bytes());
    Ok(())
}
fn text(dst: &mut Vec<u8>, s: &str) -> Result<()> {
    num(dst, s.len())?;
    dst.extend_from_slice(s.as_bytes());
    Ok(())
}
pub fn pack(ev: &EndEvidence) -> Result<Packed> {
    ensure!(
        ev.reason.is_none() && ev.allocated_bytes() <= FRAME,
        "invalid or oversized staged observation"
    );
    let mut data = Vec::with_capacity(
        64 + ev
            .reads
            .iter()
            .map(|r| {
                32 + r
                    .windows
                    .iter()
                    .map(|w| 8 + 2 * w.bases.len())
                    .sum::<usize>()
            })
            .sum::<usize>(),
    );
    data.extend_from_slice(&ev.fragment.to_le_bytes());
    data.push(ev.md as u8);
    text(&mut data, &ev.name)?;
    text(&mut data, &ev.physical)?;
    num(&mut data, ev.reads.len())?;
    for read in &ev.reads {
        text(&mut data, &read.id)?;
        num(&mut data, read.raw_len)?;
        data.push(read.reverse_slot as u8);
        data.push(read.target.is_some() as u8);
        if let Some(v) = &read.target {
            ensure!(v.start <= v.end && v.end <= read.raw_len, "invalid target");
            num(&mut data, v.start)?;
            num(&mut data, v.end)?;
        }
        num(&mut data, read.windows.len())?;
        let mut end = 0;
        for w in &read.windows {
            ensure!(
                w.start >= end
                    && w.start <= read.raw_len
                    && w.bases.len() <= read.raw_len - w.start
                    && w.bases.is_ascii()
                    && w.bases.len() == w.phred.len()
                    && w.phred.iter().all(|q| *q <= 93),
                "invalid raw window"
            );
            end = w.start + w.bases.len();
            num(&mut data, w.start)?;
            text(&mut data, &w.bases)?;
            data.extend_from_slice(&w.phred);
        }
    }
    Ok(Packed(data))
}
fn unpack(mut src: &[u8]) -> Result<EndEvidence> {
    fn take<'a>(src: &mut &'a [u8], n: usize) -> Result<&'a [u8]> {
        let (a, b) = src.split_at_checked(n).context("truncated end payload")?;
        *src = b;
        Ok(a)
    }
    fn n(s: &mut &[u8]) -> Result<usize> {
        Ok(u32::from_le_bytes(take(s, 4)?.try_into()?) as usize)
    }
    fn flag(s: &mut &[u8]) -> Result<bool> {
        let v = take(s, 1)?[0];
        ensure!(v <= 1, "invalid end flag");
        Ok(v == 1)
    }
    fn string(s: &mut &[u8]) -> Result<String> {
        let len = n(s)?;
        Ok(String::from_utf8(take(s, len)?.to_vec())?)
    }
    let fragment = u64::from_le_bytes(take(&mut src, 8)?.try_into()?);
    let md = flag(&mut src)?;
    let name = string(&mut src)?;
    let physical = string(&mut src)?;
    let count = n(&mut src)?;
    ensure!(count <= src.len() / 14, "bad read count");
    let mut reads = Vec::with_capacity(count);
    for _ in 0..count {
        let id = string(&mut src)?;
        let raw_len = n(&mut src)?;
        let reverse_slot = flag(&mut src)?;
        let target = if flag(&mut src)? {
            Some(n(&mut src)?..n(&mut src)?)
        } else {
            None
        };
        let k = n(&mut src)?;
        ensure!(k <= src.len() / 8, "bad window count");
        let mut windows = Vec::with_capacity(k);
        for _ in 0..k {
            let start = n(&mut src)?;
            let bases = string(&mut src)?;
            let phred = take(&mut src, bases.len())?.to_vec();
            windows.push(Window {
                start,
                bases,
                phred,
            });
        }
        reads.push(PhysicalRead {
            id,
            raw_len,
            reverse_slot,
            target,
            windows,
        });
    }
    ensure!(src.is_empty(), "trailing end payload");
    Ok(EndEvidence {
        fragment,
        md,
        name,
        physical,
        reason: None,
        reads,
    })
}
type Key = ([u32; 6], Option<u64>);
const FRAME: usize = 512 << 10;
const MAX_RAW: usize = 8 * FRAME;
fn weight(row: &ScRnaRow, e: &Vec<u8>) -> usize {
    std::mem::size_of::<ScRnaRow>()
        + row.cigar.capacity() * std::mem::size_of::<(u32, u8)>()
        + row.events.capacity() * std::mem::size_of::<RnaEvent>()
        + e.capacity()
        + std::mem::size_of::<Vec<u8>>()
}
#[derive(Default, Debug)]
pub struct Stats {
    pub rows: u64,
    pub runs: usize,
    pub passes: usize,
    pub fan_in: usize,
    pub scratch_peak_bytes: u64,
    pub written_bytes: u64,
    pub batch_peak_bytes: usize,
    pub intermediate_rows: u64,
    pub spill_ns: u64,
    pub merge_ns: u64,
    live: u64,
}
struct Run {
    path: TempPath,
    count: usize,
    bytes: u64,
}
struct Input {
    file: File,
    run: Run,
    frame: std::vec::IntoIter<Pair>,
}
impl Input {
    fn next_pair(&mut self) -> Result<Option<Pair>> {
        if let Some(v) = self.frame.next() {
            return Ok(Some(v));
        }
        if self.run.count == 0 {
            let mut byte = [0];
            ensure!(
                self.file.read(&mut byte)? == 0,
                "trailing evidence run data"
            );
            return Ok(None);
        }
        let mut head = [0u8; 16];
        self.file
            .read_exact(&mut head)
            .context("truncated evidence frame")?;
        let field = |i| u32::from_le_bytes(head[i..i + 4].try_into().unwrap()) as usize;
        let (n, len, decoded) = (field(0), field(4), field(8));
        ensure!(
            n > 0
                && n <= 8192
                && n <= self.run.count
                && len <= MAX_RAW + 65536
                && decoded <= MAX_RAW,
            "invalid evidence frame"
        );
        let mut buf = vec![0; len];
        self.file.read_exact(&mut buf)?;
        ensure!(
            crc32fast::hash(&buf) as usize == field(12),
            "evidence run checksum"
        );
        let raw = zstd::bulk::decompress(&buf, decoded)?;
        ensure!(raw.len() == decoded && decoded >= 4, "bad evidence size");
        let pairs: Vec<Pair> = bitcode::decode(&raw)?;
        ensure!(
            pairs.len() == n
                && pairs
                    .iter()
                    .all(|(r, e)| r.end_offset.is_some() && e.len() <= FRAME),
            "bad run row count or payload"
        );
        self.frame = pairs.into_iter();
        self.run.count -= n;
        Ok(self.frame.next())
    }
}
struct Merge {
    inputs: Vec<Input>,
    heads: BTreeMap<Key, (usize, Pair)>,
    block: u32,
    tile: u32,
    failed: bool,
}
impl Merge {
    fn open(runs: Vec<Run>, block: u32, tile: u32) -> Result<Self> {
        let mut m = Merge {
            inputs: vec![],
            heads: BTreeMap::new(),
            block,
            tile,
            failed: false,
        };
        for run in runs {
            let file = File::open(&run.path)?;
            m.inputs.push(Input {
                file,
                run,
                frame: vec![].into_iter(),
            });
            m.advance(m.inputs.len() - 1)?;
        }
        Ok(m)
    }
    fn advance(&mut self, i: usize) -> Result<()> {
        if let Some(pair) = self.inputs[i].next_pair()? {
            let key = (v2_key(&pair.0, self.block, self.tile), pair.0.end_offset);
            ensure!(
                self.heads.insert(key, (i, pair)).is_none(),
                "duplicate evidence sort key"
            );
        }
        Ok(())
    }
}
impl Iterator for Merge {
    type Item = Result<Pair>;
    fn next(&mut self) -> Option<Self::Item> {
        if self.failed {
            return None;
        }
        let (_, (i, pair)) = self.heads.pop_first()?;
        if let Err(e) = self.advance(i) {
            self.failed = true;
            return Some(Err(e));
        }
        Some(Ok(pair))
    }
}
fn frame(rows: &[Pair]) -> Result<Vec<u8>> {
    let raw = bitcode::encode(rows);
    ensure!(raw.len() <= MAX_RAW, "oversized evidence frame");
    let buf = zstd::bulk::compress(&raw, 1)?;
    let mut v = Vec::with_capacity(16 + buf.len());
    for x in [
        rows.len() as u32,
        buf.len() as u32,
        raw.len() as u32,
        crc32fast::hash(&buf),
    ] {
        v.extend_from_slice(&x.to_le_bytes());
    }
    v.extend_from_slice(&buf);
    Ok(v)
}
fn write_run(
    dir: &TempDir,
    source: impl Iterator<Item = Result<Pair>>,
    m: &mut Stats,
) -> Result<Run> {
    let mut f = NamedTempFile::new_in(dir.path())?;
    let mut writer = BufWriter::with_capacity(1 << 20, f.as_file_mut());
    let mut pending = vec![];
    let mut batch = Vec::new();
    let mut used = 0;
    let mut count = 0;
    let width = crate::threads::current().map_or(1, |p| p.current_num_threads().min(8));
    let mut flush = |pending: &mut Vec<Vec<Pair>>| -> Result<()> {
        if pending.len() == 1 {
            writer.write_all(&frame(&pending[0])?)?;
        } else if !pending.is_empty() {
            let frames = crate::threads::run(|| {
                pending
                    .par_iter()
                    .map(|v| frame(v))
                    .collect::<Result<Vec<_>>>()
            })?;
            for data in frames {
                writer.write_all(&data)?;
            }
        }
        pending.clear();
        Ok(())
    };
    for pair in source {
        let pair = pair?;
        let size = weight(&pair.0, &pair.1);
        if !batch.is_empty() && (used + size > FRAME || batch.len() >= 8192) {
            pending.push(std::mem::take(&mut batch));
            used = 0;
            if pending.len() >= width {
                flush(&mut pending)?;
            }
        }
        used += size;
        batch.push(pair);
        count += 1;
    }
    if !batch.is_empty() {
        pending.push(batch);
    }
    flush(&mut pending)?;
    writer.flush()?;
    drop(writer);
    let bytes = f.as_file().metadata()?.len();
    m.written_bytes += bytes;
    m.live += bytes;
    m.scratch_peak_bytes = m.scratch_peak_bytes.max(m.live);
    Ok(Run {
        path: f.into_temp_path(),
        count,
        bytes,
    })
}
fn descriptor_limit() -> usize {
    #[cfg(unix)]
    {
        let mut lim = libc::rlimit {
            rlim_cur: 0,
            rlim_max: 0,
        };
        // SAFETY: lim is a writable rlimit and getrlimit retains no pointer.
        if unsafe { libc::getrlimit(libc::RLIMIT_NOFILE, &mut lim) } == 0 {
            return (lim.rlim_cur as usize).saturating_sub(24).min(32);
        }
    }
    16
}
pub struct EndSort {
    dir: Option<TempDir>,
    limit: usize,
    max_rows: usize,
    block: u32,
    tile: u32,
    used: usize,
    batch: Vec<Pair>,
    runs: Vec<Run>,
    stats: Stats,
    last: Instant,
}
impl EndSort {
    pub fn new(
        dir: Option<&Path>,
        memory: bool,
        mb: usize,
        rows: usize,
        block: u32,
        tile: u32,
    ) -> Result<Self> {
        let bytes = mb.checked_mul(1 << 20).context("end_memory_mb overflow")?;
        ensure!(
            mb >= 64 && rows > 0 && block > 0 && tile > 0,
            "end_memory_mb must be >=64 MiB and sizes positive"
        );
        let dir = if memory {
            None
        } else {
            prepare_temp_dir(dir)?;
            Some(match dir {
                Some(d) => tempfile::tempdir_in(d)?,
                None => tempfile::tempdir()?,
            })
        };
        let fan_in = descriptor_limit().min(bytes / (4 << 20));
        ensure!(
            memory || fan_in >= 2,
            "insufficient file descriptors for end sort"
        );
        log::info!(
            "RNA ends scratch={:?} budget={} MiB fan_in={}",
            dir.as_ref().map(|d| d.path()),
            mb,
            fan_in
        );
        Ok(Self {
            dir,
            limit: bytes / 2,
            max_rows: rows,
            block,
            tile,
            used: 0,
            batch: vec![],
            runs: vec![],
            stats: Stats {
                fan_in,
                ..Default::default()
            },
            last: Instant::now(),
        })
    }
    fn order(&mut self) {
        let (b, t) = (self.block, self.tile);
        let key = |(r, _): &Pair| (v2_key(r, b, t), r.end_offset);
        if self.batch.len() > 8192 && crate::threads::current().is_some() {
            crate::threads::run(|| self.batch.par_sort_unstable_by_key(key))
        } else {
            self.batch.sort_unstable_by_key(key)
        }
    }
    fn spill(&mut self) -> Result<()> {
        if self.batch.is_empty() {
            return Ok(());
        }
        let start = Instant::now();
        self.order();
        let run = write_run(
            self.dir
                .as_ref()
                .context("end_staging='memory' exceeded budget; select disk")?,
            std::mem::take(&mut self.batch).into_iter().map(Ok),
            &mut self.stats,
        )?;
        self.stats.spill_ns += start.elapsed().as_nanos() as u64;
        self.runs.push(run);
        self.stats.runs += 1;
        self.used = 0;
        Ok(())
    }
    pub fn push(&mut self, row: ScRnaRow, ev: EndEvidence) -> Result<()> {
        self.push_packed(row, pack(&ev)?)
    }
    pub fn push_packed(&mut self, mut row: ScRnaRow, Packed(ev): Packed) -> Result<()> {
        let size = weight(&row, &ev) + std::mem::size_of::<Pair>();
        ensure!(
            size <= FRAME,
            "single evidence record exceeds sort frame limit"
        );
        if self.used + size > self.limit {
            ensure!(
                self.dir.is_some(),
                "end_staging='memory' needs {} bytes, available {}; select end_staging='disk'",
                self.used + size,
                self.limit
            );
            self.spill()?;
        }
        // The old offset slot now holds a deterministic tie breaker, never a file position.
        row.end_offset = Some(self.stats.rows);
        self.stats.rows += 1;
        self.used += size;
        self.stats.batch_peak_bytes = self.stats.batch_peak_bytes.max(self.used);
        self.batch.push((row, ev));
        if self.dir.is_some() && self.batch.len() >= self.max_rows {
            self.spill()?;
        }
        if self.last.elapsed().as_secs() >= 30 {
            log::info!("RNA end sort {:?}", self.stats);
            self.last = Instant::now();
        }
        Ok(())
    }
    pub fn finish(
        mut self,
    ) -> Result<(impl Iterator<Item = Result<(ScRnaRow, EndEvidence)>>, Stats)> {
        let mut merged: Box<dyn Iterator<Item = Result<Pair>>> = if self.dir.is_none() {
            self.order();
            Box::new(self.batch.into_iter().map(Ok))
        } else {
            self.spill()?;
            let start = Instant::now();
            let dir = self.dir.unwrap();
            let fan = self.stats.fan_in;
            while self.runs.len() > fan {
                let mut old = std::mem::take(&mut self.runs).into_iter();
                // Carry untouched runs forward once the remaining cursors fit.
                while self.runs.len() + old.len() > fan && old.len() > 1 {
                    let needed = self.runs.len() + old.len() - fan + 1;
                    let group: Vec<_> = old.by_ref().take(fan.min(needed)).collect();
                    let bytes = group.iter().map(|r| r.bytes).sum::<u64>();
                    let source = Merge::open(group, self.block, self.tile)?;
                    let run = write_run(&dir, source, &mut self.stats)?;
                    self.stats.intermediate_rows += run.count as u64;
                    self.stats.live -= bytes;
                    self.runs.push(run);
                }
                self.runs.extend(old);
                self.stats.passes += 1;
            }
            let merge = Merge::open(self.runs, self.block, self.tile)?;
            self.stats.merge_ns = start.elapsed().as_nanos() as u64;
            Box::new(merge.map(move |x| {
                let _keep = &dir;
                x
            }))
        };
        log::info!("RNA ends final merge {:?}", self.stats);
        Ok((
            std::iter::from_fn(move || {
                merged.next().map(|x| {
                    x.and_then(|(mut row, e)| {
                        row.end_offset = None;
                        Ok((row, unpack(&e)?))
                    })
                })
            }),
            self.stats,
        ))
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn invalid_run_rejected() {
        let mut f = NamedTempFile::new().unwrap();
        f.write_all(&[1, 0, 0, 0, 1, 0, 0, 0, 8, 0, 0, 0, 0, 0, 0, 0, 1])
            .unwrap();
        let run = Run {
            path: f.into_temp_path(),
            count: 1,
            bytes: 17,
        };
        assert!(Merge::open(vec![run], 1, 1).is_err());
    }
}
