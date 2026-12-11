use crate::index::{
    chrom_to_id, clamp_u32_coord, FastaGcIndex, FlatStrings, Interval, IntervalIndex,
    StringInterner, ORDERED_CHROMS,
};
use anyhow::{Context, Result};
use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::fs::{self, File};
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

pub type ChromMask = [bool; ORDERED_CHROMS.len()];

#[derive(Clone, Copy, Debug)]
pub struct DbLoadOptions {
    /// If `Some(mask)`, only load genomic intervals on chromosomes with `mask[cid] == true`.
    /// Header presence flags (`Some(empty_index)`) are still preserved identically.
    pub chrom_mask: Option<ChromMask>,
    /// Load `overlappedGenes_*_in_benign_*` tables (only needed when `--fix-upstream-bugs` is set).
    pub load_benign_genes: bool,
}

impl Default for DbLoadOptions {
    fn default() -> Self {
        Self {
            chrom_mask: None,
            load_benign_genes: true,
        }
    }
}

#[inline]
fn chrom_allowed(mask: Option<&ChromMask>, cid: usize) -> bool {
    match mask {
        Some(m) => m[cid],
        None => true,
    }
}

#[inline]
fn mask_is_all_false(mask: Option<&ChromMask>) -> bool {
    match mask {
        Some(m) => !m.iter().any(|&b| b),
        None => false,
    }
}

#[derive(Clone, Debug)]
pub struct Transcript {
    pub strand: u8, // b'+' or b'-'
    pub gene_name: String,
    pub tx_name: String,
    pub cds_start: i64,
    pub cds_end: i64,
    pub exon_off: u32,
    pub exon_len: u32,
    pub complete_cds_len: i64,
}

pub struct GeneTrack {
    pub index: IntervalIndex<Transcript>,
    exon_starts: Vec<u32>,
    exon_ends: Vec<u32>,
}

impl GeneTrack {
    #[inline]
    pub fn exon_starts(&self, tx: &Transcript) -> &[u32] {
        let a = tx.exon_off as usize;
        &self.exon_starts[a..a + tx.exon_len as usize]
    }

    #[inline]
    pub fn exon_ends(&self, tx: &Transcript) -> &[u32] {
        let a = tx.exon_off as usize;
        &self.exon_ends[a..a + tx.exon_len as usize]
    }
}

#[derive(Clone, Copy, Debug)]
pub struct BenignSvRef {
    source_off: u32,
    coord_off: u32,
    af_off: u32,
    af_end: u32,
    af_val: f64, // NAN represents None
}

pub struct BenignTrack {
    pub index: IntervalIndex<BenignSvRef>,
    arena: String,
}

impl BenignTrack {
    pub fn empty() -> Self {
        Self {
            index: IntervalIndex::empty(),
            arena: String::new(),
        }
    }

    #[inline]
    pub fn source(&self, r: &BenignSvRef) -> &str {
        &self.arena[r.source_off as usize..r.coord_off as usize]
    }

    #[inline]
    pub fn coord(&self, r: &BenignSvRef) -> &str {
        &self.arena[r.coord_off as usize..r.af_off as usize]
    }

    #[inline]
    pub fn af_str(&self, r: &BenignSvRef) -> &str {
        &self.arena[r.af_off as usize..r.af_end as usize]
    }

    #[inline]
    pub fn af_val(&self, r: &BenignSvRef) -> Option<f64> {
        if r.af_val.is_nan() {
            None
        } else {
            Some(r.af_val)
        }
    }
}

#[derive(Clone, Debug)]
pub struct PathogenicSv {
    pub phen: String,
    pub hpo: String,
    pub source: String,
    pub coord: String,
    pub coord_start: Option<i64>,
    pub coord_end: Option<i64>,
}

pub struct PathogenicSnvTrack {
    pub index: IntervalIndex<u32>,
    pub phens: FlatStrings,
}

impl PathogenicSnvTrack {
    pub fn empty() -> Self {
        Self {
            index: IntervalIndex::empty(),
            phens: FlatStrings::new(),
        }
    }

    #[inline]
    pub fn phen(&self, id: u32) -> &str {
        self.phens.get(id)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct RegElementRef {
    pub db_id: u16,
    pub gene_len: u16,
    pub gene_off: u32,
}

pub struct RegElementTrack {
    pub index: IntervalIndex<RegElementRef>,
    pub db_names: FlatStrings,
    pub gene_names: FlatStrings,
    pub gene_ids: Vec<u32>,
}

impl RegElementTrack {
    pub fn empty() -> Self {
        Self {
            index: IntervalIndex::empty(),
            db_names: FlatStrings::new(),
            gene_names: FlatStrings::new(),
            gene_ids: Vec::new(),
        }
    }

    #[inline]
    pub fn db_name(&self, r: RegElementRef) -> &str {
        self.db_names.get(r.db_id as u32)
    }

    #[inline]
    pub fn genes(&self, r: RegElementRef) -> &[u32] {
        let a = r.gene_off as usize;
        &self.gene_ids[a..a + r.gene_len as usize]
    }

    #[inline]
    pub fn gene_name(&self, id: u32) -> &str {
        self.gene_names.get(id)
    }
}

pub struct RepeatTrack {
    pub index: IntervalIndex<u32>,
    pub types: FlatStrings,
}

impl RepeatTrack {
    pub fn empty() -> Self {
        Self {
            index: IntervalIndex::empty(),
            types: FlatStrings::new(),
        }
    }

    #[inline]
    pub fn repeat_type(&self, id: u32) -> &str {
        self.types.get(id)
    }
}

#[derive(Clone, Debug)]
pub struct BlacklistItem {
    pub coord: String,
    pub characteristics: String,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum GeneTableAgg {
    ClinGen,
    OmimId,
    Morbid,
    LoeufAndScores,
    FloatScores,
    NoneOnFull,
}

pub struct GeneTable {
    pub name: String,
    pub cols: Vec<String>,
    pub agg: GeneTableAgg,
    pub rows: FxHashMap<String, Vec<String>>,
}

pub struct AnnotSvDb {
    pub genes: GeneTrack,
    pub tx_versions: FxHashMap<String, String>,
    pub cytoband: Option<IntervalIndex<String>>,

    pub benign_gain: BenignTrack,
    pub benign_loss: BenignTrack,
    pub benign_ins: BenignTrack,
    pub benign_inv: BenignTrack,
    pub benign_gain_genes: FxHashMap<String, Vec<String>>,
    pub benign_loss_genes: FxHashMap<String, Vec<String>>,

    pub patho_gain: IntervalIndex<PathogenicSv>,
    pub patho_loss: IntervalIndex<PathogenicSv>,
    pub patho_ins: IntervalIndex<PathogenicSv>,
    pub has_patho_inv: bool,
    pub patho_inv: IntervalIndex<PathogenicSv>,
    pub patho_snvindel: PathogenicSnvTrack,

    pub re_tracks: Vec<RegElementTrack>,

    pub fasta_gc: Option<FastaGcIndex>,
    pub repeats: Option<RepeatTrack>,
    pub gaps: Option<IntervalIndex<String>>,
    pub segdups: Option<IntervalIndex<String>>,
    pub blacklist: Option<IntervalIndex<BlacklistItem>>,

    pub gene_tables: Vec<GeneTable>,
    pub hi_by_gene: FxHashMap<String, String>,
    pub ts_by_gene: FxHashMap<String, String>,
    pub morbid_genes: FxHashMap<String, ()>,
}

fn open_text_or_gz(path: &Path) -> Result<Box<dyn BufRead>> {
    let f = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut reader = BufReader::with_capacity(1 << 20, f);
    let is_gz = {
        let peek = reader.fill_buf()?;
        peek.len() >= 2 && peek[0] == 0x1f && peek[1] == 0x8b
    };
    if is_gz {
        Ok(Box::new(BufReader::with_capacity(
            1 << 20,
            MultiGzDecoder::new(reader),
        )))
    } else {
        Ok(Box::new(reader))
    }
}

fn empty_buckets<T>() -> Vec<Vec<Interval<T>>> {
    (0..ORDERED_CHROMS.len()).map(|_| Vec::new()).collect()
}

fn compute_complete_cds_len(starts: &[u32], ends: &[u32], cds_start: i64, cds_end: i64) -> i64 {
    let mut total = 0i64;
    for (&au, &bu) in starts.iter().zip(ends.iter()) {
        let a = au as i64;
        let b = bu as i64;
        if a < cds_start {
            if b < cds_start {
                continue;
            }
            total += b - cds_start;
            continue;
        }
        if b > cds_end {
            if a > cds_end {
                continue;
            }
            total += cds_end - a;
            continue;
        }
        total += b - a;
    }
    total
}

fn push_u32_csv(s: &str, out: &mut Vec<u32>) -> usize {
    let before = out.len();
    for x in s.split(',') {
        if !x.is_empty() {
            if let Ok(v) = x.parse::<i64>() {
                out.push(clamp_u32_coord(v));
            }
        }
    }
    out.len() - before
}

#[inline]
fn parse_u32_coord(s: &str) -> Option<u32> {
    let bytes = s.as_bytes();
    if bytes.is_empty() {
        return None;
    }
    if bytes[0] == b'-' {
        return s.parse::<i64>().ok().map(clamp_u32_coord);
    }
    let mut acc = 0u64;
    for &b in bytes {
        let d = b.wrapping_sub(b'0');
        if d > 9 {
            return None;
        }
        acc = acc.saturating_mul(10).saturating_add(d as u64);
    }
    Some(acc.min(u32::MAX as u64) as u32)
}

#[inline]
fn line_chrom_id(t: &str) -> Option<(usize, &str)> {
    let tab = memchr::memchr(b'\t', t.as_bytes())?;
    let cid = chrom_to_id(&t[..tab])?;
    Some((cid, &t[tab + 1..]))
}

fn load_genes(path: &Path, mask: Option<&ChromMask>) -> Result<GeneTrack> {
    if !path.exists() {
        return Err(anyhow::anyhow!("open {}: file not found", path.display()));
    }
    if mask_is_all_false(mask) {
        return Ok(GeneTrack {
            index: IntervalIndex::empty(),
            exon_starts: Vec::new(),
            exon_ends: Vec::new(),
        });
    }
    let mut buckets = empty_buckets();
    let mut exon_starts: Vec<u32> = Vec::new();
    let mut exon_ends: Vec<u32> = Vec::new();
    let f = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut r = BufReader::with_capacity(2 << 20, f);
    let mut line = String::with_capacity(512);
    while r.read_line(&mut line)? > 0 {
        let t = line.trim_end_matches(&['\r', '\n'][..]);
        if !t.is_empty() {
            if let Some((cid, rest)) = line_chrom_id(t) {
                if chrom_allowed(mask, cid) {
                    let mut it = rest.split('\t');
                    let start: i64 = it.next().and_then(|s| s.parse().ok()).unwrap_or(0);
                    let end: i64 = it.next().and_then(|s| s.parse().ok()).unwrap_or(0);
                    let strand = it.next().and_then(|s| s.as_bytes().first().copied()).unwrap_or(b'+');
                    let gene_name = it.next().unwrap_or("").to_string();
                    let tx_name = it.next().unwrap_or("").to_string();
                    let cds_start: i64 = it.next().and_then(|s| s.parse().ok()).unwrap_or(end);
                    let cds_end: i64 = it.next().and_then(|s| s.parse().ok()).unwrap_or(end);
                    let exon_off = exon_starts.len() as u32;
                    let ns = push_u32_csv(it.next().unwrap_or(""), &mut exon_starts);
                    let ne = push_u32_csv(it.next().unwrap_or(""), &mut exon_ends);
                    let exon_len = ns.min(ne);
                    exon_starts.truncate(exon_off as usize + exon_len);
                    exon_ends.truncate(exon_off as usize + exon_len);
                    let complete_cds_len = compute_complete_cds_len(
                        &exon_starts[exon_off as usize..exon_off as usize + exon_len],
                        &exon_ends[exon_off as usize..exon_off as usize + exon_len],
                        cds_start,
                        cds_end,
                    );
                    buckets[cid].push(Interval {
                        start: clamp_u32_coord(start),
                        end: clamp_u32_coord(end),
                        val: Transcript {
                            strand,
                            gene_name,
                            tx_name,
                            cds_start,
                            cds_end,
                            exon_off,
                            exon_len: exon_len as u32,
                            complete_cds_len,
                        },
                    });
                }
            }
        }
        line.clear();
    }
    exon_starts.shrink_to_fit();
    exon_ends.shrink_to_fit();
    Ok(GeneTrack {
        index: IntervalIndex::from_unsorted_buckets(buckets, true),
        exon_starts,
        exon_ends,
    })
}

fn load_tx_versions(path: &Path, skip_rows: bool) -> Result<FxHashMap<String, String>> {
    let mut map = FxHashMap::default();
    if skip_rows || !path.exists() {
        return Ok(map);
    }
    let f = File::open(path)?;
    let mut r = BufReader::with_capacity(1 << 20, f);
    let mut line = String::with_capacity(128);
    while r.read_line(&mut line)? > 0 {
        let t = line.trim_end_matches(&['\r', '\n'][..]);
        if let Some((k, v)) = t.split_once('\t') {
            map.insert(k.to_string(), v.to_string());
        }
        line.clear();
    }
    Ok(map)
}

fn load_simple_col3_bed(
    path: &Path,
    col_idx: usize,
    mask: Option<&ChromMask>,
) -> Result<Option<IntervalIndex<String>>> {
    if !path.exists() {
        return Ok(None);
    }
    if mask_is_all_false(mask) {
        return Ok(Some(IntervalIndex::empty()));
    }
    let mut buckets = empty_buckets();
    let f = File::open(path)?;
    let mut r = BufReader::with_capacity(1 << 20, f);
    let mut line = String::with_capacity(256);
    while r.read_line(&mut line)? > 0 {
        let t = line.trim_end_matches(&['\r', '\n'][..]);
        if !t.is_empty() && !t.starts_with('#') {
            if let Some((cid, rest)) = line_chrom_id(t) {
                if chrom_allowed(mask, cid) {
                    let mut it = rest.split('\t');
                    let s_str = it.next().unwrap_or("");
                    let e_str = it.next().unwrap_or("");
                    // col_idx is >= 3; already consumed cols 0, 1, 2
                    let val_opt = it.nth(col_idx - 3);
                    if let Some(val_s) = val_opt {
                        if let (Ok(start), Ok(end)) = (s_str.parse::<i64>(), e_str.parse::<i64>()) {
                            buckets[cid].push(Interval {
                                start: clamp_u32_coord(start),
                                end: clamp_u32_coord(end),
                                val: val_s.to_string(),
                            });
                        }
                    }
                }
            }
        }
        line.clear();
    }
    Ok(Some(IntervalIndex::from_unsorted_buckets(buckets, true)))
}

fn load_benign_bed(path: &Path, min_af: f64, mask: Option<&ChromMask>) -> Result<BenignTrack> {
    if !path.exists() || mask_is_all_false(mask) {
        return Ok(BenignTrack::empty());
    }
    let mut buckets = empty_buckets();
    let mut arena = String::new();
    let f = File::open(path)?;
    let mut r = BufReader::with_capacity(2 << 20, f);
    let mut line = String::with_capacity(256);
    while r.read_line(&mut line)? > 0 {
        let t = line.trim_end_matches(&['\r', '\n'][..]);
        if !t.is_empty() && !t.starts_with('#') {
            if let Some((cid, rest)) = line_chrom_id(t) {
                if chrom_allowed(mask, cid) {
                    let mut count = 1usize; // col0 already consumed
                    let mut s_str = "";
                    let mut e_str = "";
                    let mut prev2 = "";
                    let mut prev1 = "";
                    let mut prev0 = "";
                    for part in rest.split('\t') {
                        match count {
                            1 => s_str = part,
                            2 => e_str = part,
                            _ => {}
                        }
                        prev2 = prev1;
                        prev1 = prev0;
                        prev0 = part;
                        count += 1;
                    }
                    if count >= 6 {
                        let af_str = prev0;
                        let af_val = af_str.parse::<f64>().ok();
                        if let Some(v) = af_val {
                            if v < min_af {
                                line.clear();
                                continue;
                            }
                        }
                        if let (Ok(start), Ok(end)) = (s_str.parse::<i64>(), e_str.parse::<i64>()) {
                            let source_off = arena.len() as u32;
                            arena.push_str(prev2);
                            let coord_off = arena.len() as u32;
                            arena.push_str(prev1);
                            let af_off = arena.len() as u32;
                            arena.push_str(af_str);
                            let af_end = arena.len() as u32;
                            buckets[cid].push(Interval {
                                start: clamp_u32_coord(start),
                                end: clamp_u32_coord(end),
                                val: BenignSvRef {
                                    source_off,
                                    coord_off,
                                    af_off,
                                    af_end,
                                    af_val: af_val.unwrap_or(f64::NAN),
                                },
                            });
                        }
                    }
                }
            }
        }
        line.clear();
    }
    arena.shrink_to_fit();
    Ok(BenignTrack {
        index: IntervalIndex::from_unsorted_buckets(buckets, true),
        arena,
    })
}

fn load_overlapped_genes_tsv(path: &Path, skip: bool) -> Result<FxHashMap<String, Vec<String>>> {
    let mut map: FxHashMap<String, Vec<String>> = FxHashMap::default();
    if skip || !path.exists() {
        return Ok(map);
    }
    let f = File::open(path)?;
    let mut r = BufReader::with_capacity(1 << 20, f);
    let mut line = String::with_capacity(128);
    while r.read_line(&mut line)? > 0 {
        let t = line.trim_end_matches(&['\r', '\n'][..]);
        if let Some((coord, genes)) = t.split_once('\t') {
            let entry = map.entry(coord.to_string()).or_default();
            for g in genes.split(';') {
                if !g.is_empty() {
                    entry.push(g.to_string());
                }
            }
        }
        line.clear();
    }
    Ok(map)
}

fn parse_coord_start_end(coord: &str) -> (Option<i64>, Option<i64>) {
    // Matches AnnotSV's regex: [0-9]+:([0-9]+)-([0-9]+)
    if let Some(colon) = coord.find(':') {
        let left = &coord[..colon];
        if left.as_bytes().last().is_some_and(|b| b.is_ascii_digit()) {
            let right = &coord[colon + 1..];
            if let Some((a, b)) = right.split_once('-') {
                if let (Ok(s), Ok(e)) = (a.parse::<i64>(), b.parse::<i64>()) {
                    return (Some(s), Some(e));
                }
            }
        }
    }
    (None, None)
}

fn load_patho_bed(
    path: &Path,
    mask: Option<&ChromMask>,
) -> Result<(bool, IntervalIndex<PathogenicSv>)> {
    if !path.exists() {
        return Ok((false, IntervalIndex::empty()));
    }
    if mask_is_all_false(mask) {
        return Ok((true, IntervalIndex::empty()));
    }
    let mut buckets = empty_buckets();
    let f = File::open(path)?;
    let mut r = BufReader::with_capacity(1 << 20, f);
    let mut line = String::with_capacity(256);
    while r.read_line(&mut line)? > 0 {
        let t = line.trim_end_matches(&['\r', '\n'][..]);
        if !t.is_empty() && !t.starts_with('#') {
            if let Some((cid, rest)) = line_chrom_id(t) {
                if chrom_allowed(mask, cid) {
                    let mut it = rest.split('\t');
                    if let (
                        Some(s_str),
                        Some(e_str),
                        Some(phen),
                        Some(hpo),
                        Some(source),
                        Some(coord_s),
                    ) = (
                        it.next(),
                        it.next(),
                        it.next(),
                        it.next(),
                        it.next(),
                        it.next(),
                    ) {
                        if let (Ok(start), Ok(end)) = (s_str.parse::<i64>(), e_str.parse::<i64>()) {
                            let coord = coord_s.to_string();
                            let (cs, ce) = parse_coord_start_end(&coord);
                            buckets[cid].push(Interval {
                                start: clamp_u32_coord(start),
                                end: clamp_u32_coord(end),
                                val: PathogenicSv {
                                    phen: phen.to_string(),
                                    hpo: hpo.to_string(),
                                    source: source.to_string(),
                                    coord,
                                    coord_start: cs,
                                    coord_end: ce,
                                },
                            });
                        }
                    }
                }
            }
        }
        line.clear();
    }
    Ok((true, IntervalIndex::from_unsorted_buckets(buckets, true)))
}

fn load_patho_snvindel(path: &Path, mask: Option<&ChromMask>) -> Result<PathogenicSnvTrack> {
    if !path.exists() || mask_is_all_false(mask) {
        return Ok(PathogenicSnvTrack::empty());
    }
    let mut buckets = empty_buckets();
    let mut phen_interner = StringInterner::new();
    let f = File::open(path)?;
    let mut r = BufReader::with_capacity(2 << 20, f);
    let mut line = String::with_capacity(256);
    while r.read_line(&mut line)? > 0 {
        let t = line.trim_end_matches(&['\r', '\n'][..]);
        if !t.is_empty() && !t.starts_with('#') {
            if let Some((cid, rest)) = line_chrom_id(t) {
                if chrom_allowed(mask, cid) {
                    let mut it = rest.split('\t');
                    if let (Some(s_str), Some(e_str), Some(phen)) =
                        (it.next(), it.next(), it.next())
                    {
                        if let (Ok(start), Ok(end)) = (s_str.parse::<i64>(), e_str.parse::<i64>()) {
                            let phen_id = phen_interner.intern(phen);
                            buckets[cid].push(Interval {
                                start: clamp_u32_coord(start),
                                end: clamp_u32_coord(end),
                                val: phen_id,
                            });
                        }
                    }
                }
            }
        }
        line.clear();
    }
    Ok(PathogenicSnvTrack {
        index: IntervalIndex::from_unsorted_buckets(buckets, true),
        phens: phen_interner.into_flat(),
    })
}

/// Dynamically build a promoter regulatory-element index in memory from loaded gene transcripts,
/// matching `AnnotSV-regulatoryelements.tcl:checkPromoterFile` (lines 92-118) when
/// `promoter_<N>bp_<tx>_<gb>.sorted.bed` does not exist on disk.
fn build_promoter_index_from_genes(
    genes: &GeneTrack,
    tx: &str,
    promoter_size: u32,
) -> RegElementTrack {
    use std::collections::{BTreeMap, BTreeSet};
    let mut db_interner = StringInterner::new();
    let db_id = db_interner.intern(&format!("{tx}_promoter")) as u16;
    let mut gene_interner = StringInterner::new();
    let mut gene_ids: Vec<u32> = Vec::new();
    let prom_sz = promoter_size as i64;
    let mut buckets = empty_buckets();
    for (cid, bucket) in buckets.iter_mut().enumerate().take(ORDERED_CHROMS.len()) {
        let mut by_span: BTreeMap<(u32, u32), BTreeSet<&str>> = BTreeMap::new();
        for iv in genes.index.iter_chrom(cid) {
            let (p_left, p_right) = if iv.val.strand == b'+' {
                (clamp_u32_coord(iv.start as i64 - prom_sz), iv.start)
            } else if iv.val.strand == b'-' {
                (iv.end, clamp_u32_coord(iv.end as i64 + prom_sz))
            } else {
                continue;
            };
            by_span
                .entry((p_left, p_right))
                .or_default()
                .insert(iv.val.gene_name.as_str());
        }
        for ((start, end), gset) in by_span {
            let gene_off = gene_ids.len() as u32;
            for g in gset {
                gene_ids.push(gene_interner.intern(g));
            }
            let gene_len = (gene_ids.len() - gene_off as usize).min(u16::MAX as usize) as u16;
            bucket.push(Interval {
                start,
                end,
                val: RegElementRef {
                    db_id,
                    gene_len,
                    gene_off,
                },
            });
        }
    }
    gene_ids.shrink_to_fit();
    RegElementTrack {
        index: IntervalIndex::from_unsorted_buckets(buckets, true),
        db_names: db_interner.into_flat(),
        gene_names: gene_interner.into_flat(),
        gene_ids,
    }
}

fn load_re_bed(path: &Path, mask: Option<&ChromMask>) -> Result<Option<RegElementTrack>> {
    if !path.exists() {
        return Ok(None);
    }
    if mask_is_all_false(mask) {
        return Ok(Some(RegElementTrack::empty()));
    }
    let mut buckets = empty_buckets();
    let mut db_interner = StringInterner::new();
    let mut gene_interner = StringInterner::new();
    let mut gene_ids: Vec<u32> = Vec::new();
    let f = File::open(path)?;
    let mut r = BufReader::with_capacity(2 << 20, f);
    let mut line = String::with_capacity(256);
    while r.read_line(&mut line)? > 0 {
        let t = line.trim_end_matches(&['\r', '\n'][..]);
        if !t.is_empty() && !t.starts_with('#') {
            if let Some((cid, rest)) = line_chrom_id(t) {
                if chrom_allowed(mask, cid) {
                    let mut it = rest.split('\t');
                    let start = it.next().and_then(parse_u32_coord).unwrap_or(0);
                    let end = it.next().and_then(parse_u32_coord).unwrap_or(0);
                    let db_name = it.next().unwrap_or("");
                    let genes_s = it.next().unwrap_or("");
                    let db_id = db_interner.intern(db_name) as u16;
                    let gene_off = gene_ids.len() as u32;
                    for g in genes_s.split(';') {
                        if !g.is_empty() {
                            gene_ids.push(gene_interner.intern(g));
                        }
                    }
                    let gene_len =
                        (gene_ids.len() - gene_off as usize).min(u16::MAX as usize) as u16;
                    buckets[cid].push(Interval {
                        start,
                        end,
                        val: RegElementRef {
                            db_id,
                            gene_len,
                            gene_off,
                        },
                    });
                }
            }
        }
        line.clear();
    }
    gene_ids.shrink_to_fit();
    Ok(Some(RegElementTrack {
        index: IntervalIndex::from_unsorted_buckets(buckets, true),
        db_names: db_interner.into_flat(),
        gene_names: gene_interner.into_flat(),
        gene_ids,
    }))
}

fn load_repeats(dir: &Path, mask: Option<&ChromMask>) -> Result<Option<RepeatTrack>> {
    let Some(path) = find_first_matching(dir, "_Repeat.sorted.bed") else {
        return Ok(None);
    };
    if mask_is_all_false(mask) {
        return Ok(Some(RepeatTrack::empty()));
    }
    let mut buckets = empty_buckets();
    let mut type_interner = StringInterner::new();
    let f = File::open(path)?;
    let mut r = BufReader::with_capacity(4 << 20, f);
    let mut line = String::with_capacity(128);
    while r.read_line(&mut line)? > 0 {
        let t = line.trim_end_matches(&['\r', '\n'][..]);
        if !t.is_empty() && !t.starts_with('#') {
            if let Some((cid, rest)) = line_chrom_id(t) {
                if chrom_allowed(mask, cid) {
                    let mut it = rest.split('\t');
                    let start = it.next().and_then(parse_u32_coord).unwrap_or(0);
                    let end = it.next().and_then(parse_u32_coord).unwrap_or(0);
                    let rtype = it.next().unwrap_or("");
                    let rtype_id = type_interner.intern(rtype);
                    buckets[cid].push(Interval {
                        start,
                        end,
                        val: rtype_id,
                    });
                }
            }
        }
        line.clear();
    }
    Ok(Some(RepeatTrack {
        index: IntervalIndex::from_unsorted_buckets(buckets, true),
        types: type_interner.into_flat(),
    }))
}

fn load_blacklist(
    dir: &Path,
    mask: Option<&ChromMask>,
) -> Result<Option<IntervalIndex<BlacklistItem>>> {
    let Some(path) = find_first_matching(dir, "_ENCODEblacklist.sorted.bed") else {
        return Ok(None);
    };
    if mask_is_all_false(mask) {
        return Ok(Some(IntervalIndex::empty()));
    }
    let mut buckets = empty_buckets();
    let f = File::open(path)?;
    let mut r = BufReader::with_capacity(1 << 20, f);
    let mut line = String::with_capacity(128);
    while r.read_line(&mut line)? > 0 {
        let t = line.trim_end_matches(&['\r', '\n'][..]);
        if !t.is_empty() && !t.starts_with('#') {
            if let Some((cid, rest)) = line_chrom_id(t) {
                if chrom_allowed(mask, cid) {
                    let mut it = rest.split('\t');
                    if let (Some(s_str), Some(e_str), Some(coord), Some(characteristics)) =
                        (it.next(), it.next(), it.next(), it.next())
                    {
                        if let (Ok(start), Ok(end)) = (s_str.parse::<i64>(), e_str.parse::<i64>()) {
                            buckets[cid].push(Interval {
                                start: clamp_u32_coord(start),
                                end: clamp_u32_coord(end),
                                val: BlacklistItem {
                                    coord: coord.to_string(),
                                    characteristics: characteristics.to_string(),
                                },
                            });
                        }
                    }
                }
            }
        }
        line.clear();
    }
    Ok(Some(IntervalIndex::from_unsorted_buckets(buckets, true)))
}

fn find_first_matching(dir: &Path, suffix: &str) -> Option<PathBuf> {
    let mut matches: Vec<PathBuf> = fs::read_dir(dir)
        .ok()?
        .flatten()
        .map(|e| e.path())
        .filter(|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.ends_with(suffix))
        })
        .collect();
    matches.sort();
    matches.pop()
}

fn load_gene_table(path: &Path, header_only: bool) -> Result<GeneTable> {
    let fname = path
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or("")
        .to_string();
    let agg = if fname.contains("ClinGenAnnotations.tsv") {
        GeneTableAgg::ClinGen
    } else if fname.contains("OMIM-1-annotations.tsv") {
        GeneTableAgg::OmimId
    } else if fname.contains("morbid") {
        GeneTableAgg::Morbid
    } else if fname.contains("gnomAD.LOEUF.pLI.annotations.tsv") {
        GeneTableAgg::LoeufAndScores
    } else {
        // Matches AnnotSV-write.tcl line 1138: every other table checks is_tcl_decimal_score on full rows.
        GeneTableAgg::FloatScores
    };

    let mut r = open_text_or_gz(path)?;
    let mut hdr_line = String::new();
    r.read_line(&mut hdr_line)?;
    let hdr_parts: Vec<&str> = hdr_line.trim_end_matches(&['\r', '\n'][..]).split('\t').collect();
    let cols: Vec<String> = hdr_parts.iter().skip(1).map(|s| (*s).to_string()).collect();
    let ncols = cols.len();

    let mut rows: FxHashMap<String, Vec<String>> = FxHashMap::default();
    if header_only {
        return Ok(GeneTable {
            name: fname,
            cols,
            agg,
            rows,
        });
    }
    let mut line = String::with_capacity(256);
    while r.read_line(&mut line)? > 0 {
        let t = line.trim_end_matches(&['\r', '\n'][..]);
        if !t.is_empty() {
            // Exact AnnotSV-extann.tcl lines 99-100: replace { and } with ( and )
            let clean;
            let s_ref: &str = if t.as_bytes().iter().any(|&b| b == b'{' || b == b'}') {
                clean = t.replace('{', "(").replace('}', ")");
                clean.as_str()
            } else {
                t
            };
            let mut it = s_ref.split('\t');
            let gene = it.next().unwrap_or("");
            if !gene.is_empty() {
                let mut vals: Vec<String> = it.map(|s| s.to_string()).collect();
                vals.resize(ncols, String::new());
                rows.insert(gene.to_string(), vals);
            }
        }
        line.clear();
    }
    Ok(GeneTable {
        name: fname,
        cols,
        agg,
        rows,
    })
}

/// Dynamically discover all `.tsv` and `.tsv.gz` files under `Gene-based/*/`
/// in deterministic alphabetical `(subdir, filename)` order (matching AnnotSV 3.5+
/// AND automatically picking up future annual `Annotations_Human` database updates).
fn discover_gene_based_files(gene_based_dir: &Path) -> Vec<PathBuf> {
    let Ok(rd) = fs::read_dir(gene_based_dir) else {
        return Vec::new();
    };
    let mut subdirs: Vec<(String, PathBuf)> = rd
        .filter_map(|e| e.ok())
        .filter(|e| e.path().is_dir())
        .map(|e| (e.file_name().to_string_lossy().into_owned(), e.path()))
        .collect();
    subdirs.sort_by(|a, b| a.0.cmp(&b.0));

    let mut files = Vec::new();
    for (_sub_name, sub_path) in subdirs {
        let Ok(sub_rd) = fs::read_dir(&sub_path) else {
            continue;
        };
        let mut entries: Vec<(String, PathBuf)> = sub_rd
            .filter_map(|e| e.ok())
            .filter(|e| e.path().is_file())
            .filter_map(|e| {
                let name = e.file_name().to_string_lossy().into_owned();
                if (name.ends_with(".tsv") || name.ends_with(".tsv.gz"))
                    && !name.ends_with("_DGV_samplesInStudies.tsv")
                    && !name.ends_with("_DGV_samplesInStudies.tsv.gz")
                {
                    Some((name, e.path()))
                } else {
                    None
                }
            })
            .collect();
        entries.sort_by(|a, b| a.0.cmp(&b.0));
        for (_fname, fpath) in entries {
            files.push(fpath);
        }
    }
    files
}

impl AnnotSvDb {
    /// Load all pre-sorted AnnotSV database files for `(genome_build, tx, promoter_size)` in parallel via Rayon.
    pub fn load(
        annotations_dir: &Path,
        genome_build: &str,
        tx: &str,
        promoter_size: u32,
        min_benign_af: f64,
    ) -> Result<Self> {
        Self::load_with_options(
            annotations_dir,
            genome_build,
            tx,
            promoter_size,
            min_benign_af,
            DbLoadOptions::default(),
        )
    }

    /// Load AnnotSV database files with optional chromosome filtering and lazy table loading.
    pub fn load_with_options(
        annotations_dir: &Path,
        genome_build: &str,
        tx: &str,
        promoter_size: u32,
        min_benign_af: f64,
        opts: DbLoadOptions,
    ) -> Result<Self> {
        let human = annotations_dir.join("Annotations_Human");
        let gb = genome_build;
        let mask = opts.chrom_mask.as_ref();
        let empty_run = mask_is_all_false(mask);

        let ordered_gene_files = discover_gene_based_files(&human.join("Gene-based"));
        let bdir = human.join(format!("SVincludedInFt/BenignSV/{gb}"));
        let pdir = human.join(format!("FtIncludedInSV/PathogenicSV/{gb}"));
        let re_dir = human.join(format!("FtIncludedInSV/RegulatoryElements/{gb}"));
        let bp_dir = human.join("BreakpointsAnnotations");
        let re_paths = [
            re_dir.join(format!("EA_{tx}_{gb}.sorted.bed")),
            re_dir.join(format!("GH_{tx}_{gb}.sorted.bed")),
            re_dir.join(format!("promoter_{promoter_size}bp_{tx}_{gb}.sorted.bed")),
            re_dir.join(format!("miRTargetLink_{tx}_{gb}.sorted.bed")),
            re_dir.join(format!("ABC_{tx}_{gb}.sorted.bed")),
            re_dir.join(format!("MPRA_{tx}_{gb}.sorted.bed")),
        ];

        // Parallelize all heavy BED/TSV loads across threads so RepeatMasker, ABC, Genes,
        // BenignSV, PathogenicSNVindel, and Gene-based tables all run concurrently.
        let (part1, (part2, part3)) = rayon::join(
            || -> Result<_> {
                let (genes, (tx_versions, cytoband)) = rayon::join(
                    || load_genes(&human.join(format!("Genes/{gb}/genes.{tx}.sorted.bed")), mask),
                    || {
                        rayon::join(
                            || {
                                load_tx_versions(
                                    &human.join(format!("Genes/{gb}/transcript_version.{tx}.tsv")),
                                    empty_run,
                                )
                            },
                            || {
                                load_simple_col3_bed(
                                    &human.join(format!(
                                        "AnyOverlap/CytoBand/{gb}/cytoBand_{gb}.formatted.sorted.bed"
                                    )),
                                    3,
                                    mask,
                                )
                            },
                        )
                    },
                );
                Ok((genes?, tx_versions?, cytoband?))
            },
            || {
                rayon::join(
                    || -> Result<_> {
                        let (b_res, p_res) = rayon::join(
                            || -> Result<_> {
                                let ((bg, bl), ((bi, bv), (bgg, blg))) = rayon::join(
                                    || {
                                        rayon::join(
                                            || {
                                                load_benign_bed(
                                                    &bdir.join(format!("benign_Gain_SV_{gb}.sorted.bed")),
                                                    min_benign_af,
                                                    mask,
                                                )
                                            },
                                            || {
                                                load_benign_bed(
                                                    &bdir.join(format!("benign_Loss_SV_{gb}.sorted.bed")),
                                                    min_benign_af,
                                                    mask,
                                                )
                                            },
                                        )
                                    },
                                    || {
                                        rayon::join(
                                            || {
                                                rayon::join(
                                                    || {
                                                        load_benign_bed(
                                                            &bdir.join(format!(
                                                                "benign_Ins_SV_{gb}.sorted.bed"
                                                            )),
                                                            min_benign_af,
                                                            mask,
                                                        )
                                                    },
                                                    || {
                                                        load_benign_bed(
                                                            &bdir.join(format!(
                                                                "benign_Inv_SV_{gb}.sorted.bed"
                                                            )),
                                                            min_benign_af,
                                                            mask,
                                                        )
                                                    },
                                                )
                                            },
                                            || {
                                                let skip_bg = !opts.load_benign_genes || empty_run;
                                                rayon::join(
                                                    || {
                                                        load_overlapped_genes_tsv(
                                                            &bdir.join(format!(
                                                                "overlappedGenes_{tx}_in_benign_Gain_SV_{gb}.tsv"
                                                            )),
                                                            skip_bg,
                                                        )
                                                    },
                                                    || {
                                                        load_overlapped_genes_tsv(
                                                            &bdir.join(format!(
                                                                "overlappedGenes_{tx}_in_benign_Loss_SV_{gb}.tsv"
                                                            )),
                                                            skip_bg,
                                                        )
                                                    },
                                                )
                                            },
                                        )
                                    },
                                );
                                Ok((bg?, bl?, bi?, bv?, bgg?, blg?))
                            },
                            || -> Result<_> {
                                let (psv_res, psnv_res) = rayon::join(
                                    || -> Result<_> {
                                        let pg = load_patho_bed(
                                            &pdir.join(format!("pathogenic_Gain_SV_{gb}.sorted.bed")),
                                            mask,
                                        )?
                                        .1;
                                        let pl = load_patho_bed(
                                            &pdir.join(format!("pathogenic_Loss_SV_{gb}.sorted.bed")),
                                            mask,
                                        )?
                                        .1;
                                        let pi = load_patho_bed(
                                            &pdir.join(format!("pathogenic_Ins_SV_{gb}.sorted.bed")),
                                            mask,
                                        )?
                                        .1;
                                        let piv = load_patho_bed(
                                            &pdir.join(format!("pathogenic_Inv_SV_{gb}.sorted.bed")),
                                            mask,
                                        )?;
                                        Ok((pg, pl, pi, piv))
                                    },
                                    || {
                                        load_patho_snvindel(
                                            &human.join(format!(
                                                "FtIncludedInSV/PathogenicSNVindel/{gb}/pathogenic_SNVindel_{gb}.sorted.bed"
                                            )),
                                            mask,
                                        )
                                    },
                                );
                                let (pg, pl, pi, piv) = psv_res?;
                                Ok((pg, pl, pi, piv, psnv_res?))
                            },
                        );
                        Ok((b_res?, p_res?))
                    },
                    || -> Result<_> {
                        let (re_res, (bp_res, gt_res)) = rayon::join(
                            || -> Result<Vec<RegElementTrack>> {
                                let loaded: Result<Vec<_>> = re_paths
                                    .par_iter()
                                    .map(|p| load_re_bed(p, mask))
                                    .collect();
                                Ok(loaded?.into_iter().flatten().collect())
                            },
                            || {
                                rayon::join(
                                    || -> Result<_> {
                                        let (repeats_res, rest_bp_res) = rayon::join(
                                            || load_repeats(&bp_dir.join(format!("Repeat/{gb}")), mask),
                                            || -> Result<_> {
                                                let fasta_gc = FastaGcIndex::open(&bp_dir.join(
                                                    format!("GCcontent/{gb}/{gb}_chromFa.fasta"),
                                                ))?;
                                                let gaps = find_first_matching(
                                                    &bp_dir.join(format!("Gap/{gb}")),
                                                    "_Gap.sorted.bed",
                                                )
                                                .map(|p| load_simple_col3_bed(&p, 3, mask))
                                                .transpose()?
                                                .flatten();
                                                let segdups = find_first_matching(
                                                    &bp_dir.join(format!("SegDup/{gb}")),
                                                    "_SegDup.sorted.bed",
                                                )
                                                .map(|p| load_simple_col3_bed(&p, 3, mask))
                                                .transpose()?
                                                .flatten();
                                                let blacklist = load_blacklist(
                                                    &bp_dir.join(format!("ENCODEblacklist/{gb}")),
                                                    mask,
                                                )?;
                                                Ok((fasta_gc, gaps, segdups, blacklist))
                                            },
                                        );
                                        let (fasta_gc, gaps, segdups, blacklist) = rest_bp_res?;
                                        Ok((fasta_gc, repeats_res?, gaps, segdups, blacklist))
                                    },
                                    || -> Result<Vec<GeneTable>> {
                                        ordered_gene_files
                                            .par_iter()
                                            .map(|p| load_gene_table(p, empty_run))
                                            .collect()
                                    },
                                )
                            },
                        );
                        Ok((re_res?, bp_res?, gt_res?))
                    },
                )
            },
        );
        let (genes, tx_versions, cytoband) = part1?;
        let (
            (benign_gain, benign_loss, benign_ins, benign_inv, benign_gain_genes, benign_loss_genes),
            (patho_gain, patho_loss, patho_ins, (has_patho_inv, patho_inv), patho_snvindel),
        ) = part2?;
        let (mut re_tracks, (fasta_gc, repeats, gaps, segdups, blacklist), gene_tables) = part3?;

        // If promoter_<promoter_size>bp_<tx>_<gb>.sorted.bed was absent on disk (e.g. -promoterSize 1500
        // with RefSeq or CHM13), generate the exact promoter track in memory from loaded genes
        // (matches AnnotSV-regulatoryelements.tcl:checkPromoterFile without mutating read-only DB dirs).
        let promoter_path = re_dir.join(format!("promoter_{promoter_size}bp_{tx}_{gb}.sorted.bed"));
        if !promoter_path.exists() && re_dir.is_dir() && promoter_size > 0 && !empty_run {
            re_tracks.push(build_promoter_index_from_genes(&genes, tx, promoter_size));
        }

        // Build quick lookups for REselect1 (HI==3, TS==3, OMIM_morbid)
        let mut hi_by_gene = FxHashMap::default();
        let mut ts_by_gene = FxHashMap::default();
        let mut morbid_genes = FxHashMap::default();
        if !empty_run {
            for gt in &gene_tables {
                if gt.agg == GeneTableAgg::ClinGen {
                    for (g, vals) in &gt.rows {
                        if let Some(hi) = vals.first() {
                            if hi != "Not yet evaluated" && !hi.is_empty() {
                                hi_by_gene.insert(g.clone(), hi.clone());
                            }
                        }
                        if let Some(ts) = vals.get(1) {
                            if ts != "Not yet evaluated" && !ts.is_empty() {
                                ts_by_gene.insert(g.clone(), ts.clone());
                            }
                        }
                    }
                } else if gt.name.contains("_morbid.tsv") {
                    for (g, vals) in &gt.rows {
                        if vals.first().is_some_and(|v| v == "yes") {
                            morbid_genes.insert(g.clone(), ());
                        }
                    }
                }
            }
        }

        Ok(Self {
            genes,
            tx_versions,
            cytoband,
            benign_gain,
            benign_loss,
            benign_ins,
            benign_inv,
            benign_gain_genes,
            benign_loss_genes,
            patho_gain,
            patho_loss,
            patho_ins,
            has_patho_inv,
            patho_inv,
            patho_snvindel,
            re_tracks,
            fasta_gc,
            repeats,
            gaps,
            segdups,
            blacklist,
            gene_tables,
            hi_by_gene,
            ts_by_gene,
            morbid_genes,
        })
    }
}
