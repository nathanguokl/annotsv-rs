use anyhow::{Context, Result};
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

#[cfg(unix)]
use std::os::unix::fs::FileExt;
#[cfg(not(unix))]
use std::io::{Read, Seek, SeekFrom};
#[cfg(not(unix))]
use std::sync::Mutex;

pub const ORDERED_CHROMS: [&str; 26] = [
    "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14", "15", "16", "17",
    "18", "19", "20", "21", "22", "X", "Y", "M", "MT",
];

/// Map a stripped or chr-prefixed chromosome string to karyotypic index 0..26.
#[inline]
pub fn chrom_to_id(raw: &str) -> Option<usize> {
    let s = if raw.len() >= 3 && raw[..3].eq_ignore_ascii_case("chr") {
        &raw[3..]
    } else {
        raw
    };
    match s {
        "1" => Some(0),
        "2" => Some(1),
        "3" => Some(2),
        "4" => Some(3),
        "5" => Some(4),
        "6" => Some(5),
        "7" => Some(6),
        "8" => Some(7),
        "9" => Some(8),
        "10" => Some(9),
        "11" => Some(10),
        "12" => Some(11),
        "13" => Some(12),
        "14" => Some(13),
        "15" => Some(14),
        "16" => Some(15),
        "17" => Some(16),
        "18" => Some(17),
        "19" => Some(18),
        "20" => Some(19),
        "21" => Some(20),
        "22" => Some(21),
        "X" => Some(22),
        "Y" => Some(23),
        "M" => Some(24),
        "MT" => Some(25),
        _ => None,
    }
}

/// Compact contiguous string table indexed by `u32` ID (zero per-string heap allocations).
#[derive(Clone, Debug)]
pub struct FlatStrings {
    buf: String,
    offsets: Vec<u32>,
}

impl FlatStrings {
    pub fn new() -> Self {
        Self {
            buf: String::new(),
            offsets: vec![0],
        }
    }

    pub fn push(&mut self, s: &str) -> u32 {
        let id = (self.offsets.len() - 1) as u32;
        self.buf.push_str(s);
        self.offsets.push(self.buf.len() as u32);
        id
    }

    #[inline]
    pub fn get(&self, id: u32) -> &str {
        let i = id as usize;
        let a = self.offsets[i] as usize;
        let b = self.offsets[i + 1] as usize;
        &self.buf[a..b]
    }

    pub fn shrink_to_fit(&mut self) {
        self.buf.shrink_to_fit();
        self.offsets.shrink_to_fit();
    }
}

impl Default for FlatStrings {
    fn default() -> Self {
        Self::new()
    }
}

/// Build-time string deduplicator that converts into a minimal read-only `FlatStrings`
/// (dropping the lookup map immediately once loading finishes).
pub struct StringInterner {
    flat: FlatStrings,
    map: FxHashMap<String, u32>,
    last_id: Option<u32>,
}

impl StringInterner {
    pub fn new() -> Self {
        Self {
            flat: FlatStrings::new(),
            map: FxHashMap::default(),
            last_id: None,
        }
    }

    #[inline]
    pub fn intern(&mut self, s: &str) -> u32 {
        if let Some(id) = self.last_id {
            if self.flat.get(id) == s {
                return id;
            }
        }
        if let Some(&id) = self.map.get(s) {
            self.last_id = Some(id);
            return id;
        }
        let id = self.flat.push(s);
        self.map.insert(s.to_string(), id);
        self.last_id = Some(id);
        id
    }

    pub fn into_flat(mut self) -> FlatStrings {
        self.flat.shrink_to_fit();
        self.flat
    }
}

impl Default for StringInterner {
    fn default() -> Self {
        Self::new()
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Interval<T> {
    pub start: u32,
    pub end: u32,
    pub val: T,
}

#[inline]
pub fn clamp_u32_coord(v: i64) -> u32 {
    v.clamp(0, u32::MAX as i64) as u32
}

/// Per-chromosome augmented sorted interval index supporting O(log N + k) overlap queries
/// while preserving exact input-sorted order (matching `bedtools intersect -sorted`).
pub struct IntervalIndex<T> {
    by_chrom: Vec<Vec<Interval<T>>>,
    prefix_max_end: Vec<Vec<u32>>,
}

impl<T> IntervalIndex<T> {
    pub fn from_unsorted_buckets(mut by_chrom: Vec<Vec<Interval<T>>>, already_sorted: bool) -> Self {
        let mut prefix_max_end = Vec::with_capacity(by_chrom.len());
        for bucket in &mut by_chrom {
            if !already_sorted || !bucket.is_sorted_by_key(|x| x.start) {
                bucket.sort_by_key(|x| x.start);
            }
            bucket.shrink_to_fit();
            let mut pmax = Vec::with_capacity(bucket.len());
            let mut cur = 0u32;
            for item in bucket.iter() {
                if item.end > cur {
                    cur = item.end;
                }
                pmax.push(cur);
            }
            prefix_max_end.push(pmax);
        }
        Self {
            by_chrom,
            prefix_max_end,
        }
    }

    pub fn empty() -> Self {
        Self {
            by_chrom: (0..ORDERED_CHROMS.len()).map(|_| Vec::new()).collect(),
            prefix_max_end: (0..ORDERED_CHROMS.len()).map(|_| Vec::new()).collect(),
        }
    }

    pub fn iter_chrom(&self, chrom: usize) -> &[Interval<T>] {
        &self.by_chrom[chrom]
    }

    /// Invoke `cb` for every interval overlapping half-open `[q_start, q_end)` in exact BED order.
    /// Matches `bedtools intersect` semantics, including zero-length BED queries (`q_start == q_end`).
    #[inline]
    pub fn for_each_overlap<'a, F: FnMut(&'a Interval<T>)>(
        &'a self,
        chrom: usize,
        q_start: i64,
        q_end: i64,
        mut cb: F,
    ) {
        self.any_overlap(chrom, q_start, q_end, |item| {
            cb(item);
            false
        });
    }

    /// Short-circuiting version of `for_each_overlap`; stops and returns `true` as soon as `pred` returns `true`.
    #[inline]
    pub fn any_overlap<'a, F: FnMut(&'a Interval<T>) -> bool>(
        &'a self,
        chrom: usize,
        q_start: i64,
        q_end: i64,
        mut pred: F,
    ) -> bool {
        let items = &self.by_chrom[chrom];
        if items.is_empty() || q_start > q_end || q_end < 0 {
            return false;
        }
        if q_start == q_end {
            // Zero-length query [P, P]: bedtools pads to [P-1, P+1) for overlap checks.
            let hi = items.partition_point(|x| (x.start as i64) <= q_start);
            if hi == 0 {
                return false;
            }
            let pmax = &self.prefix_max_end[chrom];
            let lo = pmax[..hi].partition_point(|&m| (m as i64) < q_start);
            for item in &items[lo..hi] {
                if (item.end as i64) >= q_start && pred(item) {
                    return true;
                }
            }
            return false;
        }
        let hi = items.partition_point(|x| (x.start as i64) < q_end);
        if hi == 0 {
            return false;
        }
        let pmax = &self.prefix_max_end[chrom];
        let lo = pmax[..hi].partition_point(|&m| (m as i64) <= q_start);
        for item in &items[lo..hi] {
            if (item.end as i64) > q_start && pred(item) {
                return true;
            }
        }
        false
    }

    /// Invoke `cb` for every interval that completely contains `[q_start, q_end)`.
    /// Equivalent to `bedtools intersect -a SV -b DB -f 1.0`, including zero-length DB intervals
    /// (which bedtools internally pads from `[P, P]` to `[P-1, P+1)`).
    #[inline]
    pub fn for_each_covering<'a, F: FnMut(&'a Interval<T>)>(
        &'a self,
        chrom: usize,
        q_start: i64,
        q_end: i64,
        mut cb: F,
    ) {
        self.any_covering(chrom, q_start, q_end, |item| {
            cb(item);
            false
        });
    }

    /// Short-circuiting version of `for_each_covering`.
    #[inline]
    pub fn any_covering<'a, F: FnMut(&'a Interval<T>) -> bool>(
        &'a self,
        chrom: usize,
        q_start: i64,
        q_end: i64,
        mut pred: F,
    ) -> bool {
        let items = &self.by_chrom[chrom];
        if items.is_empty() || q_start > q_end || q_end < 0 {
            return false;
        }
        if q_start == q_end {
            let hi = items.partition_point(|x| (x.start as i64) <= q_start);
            if hi == 0 {
                return false;
            }
            let pmax = &self.prefix_max_end[chrom];
            let lo = pmax[..hi].partition_point(|&m| (m as i64) < q_start);
            for item in &items[lo..hi] {
                let s = item.start as i64;
                let e = item.end as i64;
                let matched = if s < e {
                    s < q_start && e > q_start
                } else {
                    s == q_start
                };
                if matched && pred(item) {
                    return true;
                }
            }
            return false;
        }
        let hi = items.partition_point(|x| (x.start as i64) <= q_start + 1);
        if hi == 0 {
            return false;
        }
        let pmax = &self.prefix_max_end[chrom];
        let lo = pmax[..hi].partition_point(|&m| (m as i64) < q_end - 1);
        for item in &items[lo..hi] {
            let s = item.start as i64;
            let e = item.end as i64;
            let matched = if s < e {
                s <= q_start && e >= q_end
            } else {
                s - 1 <= q_start && e + 1 >= q_end
            };
            if matched && pred(item) {
                return true;
            }
        }
        false
    }

    /// Invoke `cb` for every interval completely contained inside `[q_start, q_end)`.
    /// Equivalent to `bedtools intersect -a DB -b SV -f 1.0`, including zero-length DB intervals
    /// (which bedtools pads to `[P-1, P+1)`, requiring strict interior `q_start < P < q_end`).
    #[inline]
    pub fn for_each_contained<'a, F: FnMut(&'a Interval<T>)>(
        &'a self,
        chrom: usize,
        q_start: i64,
        q_end: i64,
        mut cb: F,
    ) {
        self.any_contained(chrom, q_start, q_end, |item| {
            cb(item);
            false
        });
    }

    /// Short-circuiting version of `for_each_contained`.
    #[inline]
    pub fn any_contained<'a, F: FnMut(&'a Interval<T>) -> bool>(
        &'a self,
        chrom: usize,
        q_start: i64,
        q_end: i64,
        mut pred: F,
    ) -> bool {
        let items = &self.by_chrom[chrom];
        if items.is_empty() || q_start >= q_end || q_end <= 0 {
            return false;
        }
        let lo = items.partition_point(|x| (x.start as i64) < q_start);
        let hi = items.partition_point(|x| (x.start as i64) < q_end);
        for item in &items[lo..hi] {
            let s = item.start as i64;
            let e = item.end as i64;
            let matched = if s < e {
                e <= q_end
            } else {
                s > q_start && e < q_end
            };
            if matched && pred(item) {
                return true;
            }
        }
        false
    }
}

#[derive(Clone, Copy)]
struct FaiEntry {
    length: u64,
    offset: u64,
    line_bases: u64,
    line_bytes: u64,
}

/// Thread-safe positional-read (`pread`) FASTA reader using `.fai` index for exact
/// `bedtools nuc` GC% computation without mapping the 3.1 GB FASTA into process VMEM/RSS.
pub struct FastaGcIndex {
    #[cfg(unix)]
    file: File,
    #[cfg(not(unix))]
    file: Mutex<File>,
    entries: Vec<Option<FaiEntry>>,
}

impl FastaGcIndex {
    pub fn open(fasta_path: &Path) -> Result<Option<Self>> {
        let fai_path = fasta_path.with_extension("fasta.fai");
        if !fasta_path.exists() || !fai_path.exists() {
            return Ok(None);
        }
        let file = File::open(fasta_path).with_context(|| format!("open {}", fasta_path.display()))?;

        let mut entries = vec![None; ORDERED_CHROMS.len()];
        let fai_f = File::open(&fai_path).with_context(|| format!("open {}", fai_path.display()))?;
        for line in BufReader::new(fai_f).lines() {
            let line = line?;
            let mut it = line.split('\t');
            let Some(name) = it.next() else { continue };
            let Some(cid) = chrom_to_id(name) else { continue };
            let length: u64 = it.next().and_then(|s| s.parse().ok()).unwrap_or(0);
            let offset: u64 = it.next().and_then(|s| s.parse().ok()).unwrap_or(0);
            let line_bases: u64 = it.next().and_then(|s| s.parse().ok()).unwrap_or(50);
            let line_bytes: u64 = it.next().and_then(|s| s.parse().ok()).unwrap_or(51);
            entries[cid] = Some(FaiEntry {
                length,
                offset,
                line_bases,
                line_bytes,
            });
        }
        Ok(Some(Self {
            #[cfg(unix)]
            file,
            #[cfg(not(unix))]
            file: Mutex::new(file),
            entries,
        }))
    }

    #[cfg(unix)]
    #[inline]
    fn read_span(&self, offset: u64, buf: &mut [u8]) -> Result<usize> {
        let mut filled = 0usize;
        while filled < buf.len() {
            match self.file.read_at(&mut buf[filled..], offset + filled as u64) {
                Ok(0) => break,
                Ok(n) => filled += n,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                Err(e) => {
                    return Err(anyhow::anyhow!(
                        "pread failed on reference FASTA at byte offset {}: {e}",
                        offset + filled as u64
                    ));
                }
            }
        }
        Ok(filled)
    }

    #[cfg(not(unix))]
    fn read_span(&self, offset: u64, buf: &mut [u8]) -> Result<usize> {
        let mut f = self
            .file
            .lock()
            .map_err(|_| anyhow::anyhow!("reference FASTA mutex poisoned"))?;
        f.seek(SeekFrom::Start(offset))
            .with_context(|| format!("seek failed on reference FASTA at byte offset {offset}"))?;
        let mut filled = 0usize;
        while filled < buf.len() {
            match f.read(&mut buf[filled..]) {
                Ok(0) => break,
                Ok(n) => filled += n,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                Err(e) => {
                    return Err(anyhow::anyhow!(
                        "read failed on reference FASTA at byte offset {}: {e}",
                        offset + filled as u64
                    ));
                }
            }
        }
        Ok(filled)
    }

    /// Compute GC content string over half-open BED interval `[max(0, bp-100), bp+100)`
    /// matching `bedtools nuc` + `AnnotSV-gccontent.tcl` lines 242-245 (`0.350 (94 N)`).
    #[inline]
    pub fn gc_breakpoint_str(&self, chrom: usize, bp: i64) -> Result<String> {
        let Some(entry) = self.entries[chrom] else {
            return Ok(String::new());
        };
        let start = (bp - 100).max(0) as u64;
        let end = ((bp + 100).max(0) as u64).min(entry.length);
        if start >= end || entry.line_bases == 0 {
            return Ok(String::new());
        }
        let first_off =
            entry.offset + (start / entry.line_bases) * entry.line_bytes + (start % entry.line_bases);
        let last = end - 1;
        let last_off_excl =
            entry.offset + (last / entry.line_bases) * entry.line_bytes + (last % entry.line_bases) + 1;
        let span = (last_off_excl - first_off) as usize;

        let mut stack_buf = [0u8; 512];
        let mut heap_buf;
        let raw_buf: &mut [u8] = if span <= stack_buf.len() {
            &mut stack_buf[..span]
        } else {
            heap_buf = vec![0u8; span];
            &mut heap_buf[..]
        };
        let n_read = self.read_span(first_off, raw_buf)?;
        let bytes = &raw_buf[..n_read];

        let mut gc = 0u64;
        let mut num_n = 0u64;
        let mut num_oth = 0u64;
        let mut total = 0u64;
        let mut pos = start;
        while pos < end {
            let line_idx = pos / entry.line_bases;
            let col = pos % entry.line_bases;
            let take = (entry.line_bases - col).min(end - pos) as usize;
            let rel = (entry.offset + line_idx * entry.line_bytes + col - first_off) as usize;
            if rel + take > bytes.len() {
                break;
            }
            for &b in &bytes[rel..rel + take] {
                match b {
                    b'G' | b'C' | b'g' | b'c' => gc += 1,
                    b'A' | b'T' | b'a' | b't' => {}
                    b'N' | b'n' => num_n += 1,
                    _ => num_oth += 1,
                }
                total += 1;
            }
            pos += take as u64;
        }
        if total == 0 {
            return Ok(String::new());
        }
        let frac = gc as f64 / total as f64;
        let s = if num_n > 0 && num_oth > 0 {
            format!("{frac:.3} ({num_n} N, {num_oth} Oth)")
        } else if num_n > 0 {
            format!("{frac:.3} ({num_n} N)")
        } else if num_oth > 0 {
            format!("{frac:.3} ({num_oth} Oth)")
        } else {
            format!("{frac:.3}")
        };
        Ok(s)
    }
}

/// Remove duplicates while preserving first-seen order (AnnotSV's `RemoveRedundancyWithoutSorting`).
pub fn dedup_preserve_order<'a>(items: impl IntoIterator<Item = &'a str>) -> Vec<&'a str> {
    let mut seen: FxHashMap<&'a str, ()> = FxHashMap::default();
    let mut out = Vec::new();
    for x in items {
        if seen.insert(x, ()).is_none() {
            out.push(x);
        }
    }
    out
}
