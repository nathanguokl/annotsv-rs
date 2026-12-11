use crate::cli::{AnnotationMode, RankFilter};
use crate::db::{
    AnnotSvDb, BenignTrack, GeneTable, GeneTableAgg, PathogenicSv, Transcript,
};
use crate::index::{dedup_preserve_order, IntervalIndex};
use crate::ranking::{rank_sv_with_opts, FullRankInput, RankOutput, SplitRankInput};
use crate::vcf::{InputKind, ParsedSv, ParsedVcf};
use anyhow::Result;
use flate2::write::GzEncoder;
use flate2::Compression;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::BTreeSet;
use std::fmt::Write as FmtWrite;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

#[derive(Clone, Copy, Debug)]
pub struct AnnotateOptions {
    pub sv_min_size: i64,
    pub annotation_mode: AnnotationMode,
    pub re_select1: bool,
    pub re_select2: bool,
    pub sv_input_info: bool,
    pub rank_filter: RankFilter,
    pub fix_upstream_bugs: bool,
}

#[derive(Clone)]
pub struct BestTxHit<'a> {
    pub tx: &'a Transcript,
    pub tx_start: i64,
    pub tx_end: i64,
    pub ov_tx_len: i64,
    pub ov_cds_len: i64,
    pub cds_pct: i64,
}

fn overlapped_cds_len(db: &AnnotSvDb, tx: &Transcript, sv_start: i64, sv_end: i64) -> i64 {
    let mut total = 0i64;
    let starts = db.genes.exon_starts(tx);
    let ends = db.genes.exon_ends(tx);
    for (&ea, &eb) in starts.iter().zip(ends.iter()) {
        let mut a = ea as i64;
        let mut b = eb as i64;
        if a < tx.cds_start {
            if b < tx.cds_start {
                continue;
            }
            a = tx.cds_start;
        }
        if b > tx.cds_end {
            if a > tx.cds_end {
                continue;
            }
            b = tx.cds_end;
        }
        if sv_start < a && sv_end < a {
            break;
        }
        if sv_start > b {
            continue;
        }
        let i = sv_start.max(a);
        let j = sv_end.min(b);
        total += j - i;
    }
    total
}

/// Exact port of AnnotSV-genes.tcl best-transcript selection per gene (preserving first-seen gene order).
pub fn find_gene_overlaps<'a>(db: &'a AnnotSvDb, sv: &ParsedSv) -> Vec<BestTxHit<'a>> {
    let mut gene_order: Vec<&'a str> = Vec::new();
    let mut best_by_gene: FxHashMap<&'a str, BestTxHit<'a>> = FxHashMap::default();

    db.genes
        .index
        .for_each_overlap(sv.chrom_id, sv.pos_bed, sv.end_bed, |iv| {
            let tx = &iv.val;
            let g = tx.gene_name.as_str();
            let iv_start = iv.start as i64;
            let iv_end = iv.end as i64;
            let is_start = iv_start.max(sv.pos_bed);
            let is_end = iv_end.min(sv.end_bed);
            let ov_tx = is_end - is_start;
            let ov_cds = overlapped_cds_len(db, tx, is_start, is_end);
            let cds_pct = if tx.complete_cds_len == 0 {
                0
            } else {
                (ov_cds * 100) / tx.complete_cds_len
            };
            let cand = BestTxHit {
                tx,
                tx_start: iv_start,
                tx_end: iv_end,
                ov_tx_len: ov_tx,
                ov_cds_len: ov_cds,
                cds_pct,
            };
            match best_by_gene.get_mut(g) {
                None => {
                    gene_order.push(g);
                    best_by_gene.insert(g, cand);
                }
                Some(cur) => {
                    if cand.ov_cds_len > cur.ov_cds_len
                        || (cand.ov_cds_len == cur.ov_cds_len && cand.ov_tx_len > cur.ov_tx_len)
                    {
                        *cur = cand;
                    }
                }
            }
        });

    gene_order
        .into_iter()
        .filter_map(|g| best_by_gene.remove(g))
        .collect()
}

/// Convert embedded BED `chr:start-end` (0-based) to VCF `chr:start+1-end` (1-based)
/// matching AnnotSV-write.tcl `switchAllCoordinatesFromBEDtoVCFinLine`.
fn bed_coord_to_vcf(coord: &str) -> String {
    if let Some(colon) = coord.find(':') {
        let chr = &coord[..colon];
        if let Some((a, b)) = coord[colon + 1..].split_once('-') {
            if let Ok(st) = a.parse::<i64>() {
                return format!("{chr}:{}-{b}", st + 1);
            }
        }
    }
    coord.to_string()
}

/// Compute exact Location, Location2, Dist_nearest_SS, Nearest_SS_type, Frameshift
/// porting AnnotSV-write.tcl lines 632-896 verbatim.
fn compute_gene_impact(
    db: &AnnotSvDb,
    sv: &ParsedSv,
    hit: &BestTxHit<'_>,
) -> (String, String, String, String, &'static str, i64, i64) {
    let tx = hit.tx;
    let sv_left = sv.pos_bed;
    let sv_right = sv.end_bed;
    let strand = tx.strand;
    let exon_starts = db.genes.exon_starts(tx);
    let exon_ends = db.genes.exon_ends(tx);
    let nb_ex = exon_starts.len();
    let tx_left = exon_starts
        .first()
        .map(|&v| v as i64)
        .unwrap_or(hit.tx_start);
    let tx_right = exon_ends.last().map(|&v| v as i64).unwrap_or(hit.tx_end);

    let mut loc_start = String::new();
    let mut loc_end = String::new();
    let mut dist_left: Option<i64> = None;
    let mut ss_type_left: &'static str = "";
    let mut dist_right: Option<i64> = None;
    let mut ss_type_right: &'static str = "";

    if sv_left <= tx_left {
        if strand == b'+' {
            loc_start = "txStart".to_string();
        } else {
            loc_end = "txEnd".to_string();
        }
    }

    let mut prev_b = exon_ends.first().map(|&v| v as i64).unwrap_or(0);
    for (idx0, (&au, &bu)) in exon_starts.iter().zip(exon_ends.iter()).enumerate() {
        let a = au as i64;
        let b = bu as i64;
        let i = idx0 + 1;
        if sv_left < b {
            if sv_left > a {
                let da = sv_left - a;
                let db_d = b - sv_left;
                if i == 1 {
                    dist_left = Some(db_d);
                    ss_type_left = if strand == b'+' { "5'" } else { "3'" };
                } else if i == nb_ex || da < db_d {
                    dist_left = Some(da);
                    ss_type_left = if strand == b'+' { "3'" } else { "5'" };
                } else {
                    dist_left = Some(db_d);
                    ss_type_left = if strand == b'+' { "5'" } else { "3'" };
                }
                if strand == b'+' {
                    loc_start = format!("exon{i}");
                } else {
                    loc_end = format!("exon{}", nb_ex - i + 1);
                }
            } else if sv_left >= prev_b {
                let db_d = sv_left - prev_b;
                let da = a - sv_left;
                if db_d < da {
                    dist_left = Some(db_d);
                    ss_type_left = if strand == b'+' { "5'" } else { "3'" };
                } else {
                    dist_left = Some(da);
                    ss_type_left = if strand == b'+' { "3'" } else { "5'" };
                }
                if strand == b'+' {
                    loc_start = format!("intron{}", i - 1);
                } else {
                    loc_end = format!("intron{}", nb_ex - i + 1);
                }
            }
        }
        if sv_right < b {
            if sv_right > a {
                let da = sv_right - a;
                let db_d = b - sv_right;
                if i == 1 {
                    dist_right = Some(db_d);
                    ss_type_right = if strand == b'+' { "5'" } else { "3'" };
                } else if i == nb_ex || da < db_d {
                    dist_right = Some(da);
                    ss_type_right = if strand == b'+' { "3'" } else { "5'" };
                } else {
                    dist_right = Some(db_d);
                    ss_type_right = if strand == b'+' { "5'" } else { "3'" };
                }
                if strand == b'+' {
                    loc_end = format!("exon{i}");
                } else {
                    loc_start = format!("exon{}", nb_ex - i + 1);
                }
                break;
            } else if sv_right >= prev_b {
                let db_d = sv_right - prev_b;
                let da = a - sv_right;
                if db_d < da {
                    dist_right = Some(db_d);
                    ss_type_right = if strand == b'+' { "5'" } else { "3'" };
                } else {
                    dist_right = Some(da);
                    ss_type_right = if strand == b'+' { "3'" } else { "5'" };
                }
                if strand == b'+' {
                    loc_end = format!("intron{}", i - 1);
                } else {
                    loc_start = format!("intron{}", nb_ex - i + 1);
                }
                break;
            }
        }
        prev_b = b;
    }

    if loc_end.is_empty() || loc_start.is_empty() {
        if strand == b'+' {
            loc_end = "txEnd".to_string();
        } else {
            loc_start = "txStart".to_string();
        }
    }

    let location = format!("{loc_start}-{loc_end}");
    let (dist_ss, ss_type) = if location != "txStart-txEnd" {
        match (dist_left, dist_right) {
            (Some(l), None) => (l.to_string(), ss_type_left.to_string()),
            (None, Some(r)) => (r.to_string(), ss_type_right.to_string()),
            (Some(l), Some(r)) => {
                if r < l {
                    (r.to_string(), ss_type_right.to_string())
                } else {
                    (l.to_string(), ss_type_left.to_string())
                }
            }
            (None, None) => (String::new(), String::new()),
        }
    } else {
        (String::new(), String::new())
    };

    let (reg_left, reg_right) = if tx.cds_start == tx.cds_end {
        ("UTR", "UTR")
    } else {
        let rl = if sv_left < tx.cds_start {
            if strand == b'+' { "5'UTR" } else { "3'UTR" }
        } else if sv_left < tx.cds_end {
            "CDS"
        } else if strand == b'+' {
            "3'UTR"
        } else {
            "5'UTR"
        };
        let rr = if sv_right < tx.cds_start {
            if strand == b'+' { "5'UTR" } else { "3'UTR" }
        } else if sv_right < tx.cds_end {
            "CDS"
        } else if strand == b'+' {
            "3'UTR"
        } else {
            "5'UTR"
        };
        (rl, rr)
    };
    let (reg_start, reg_end) = if strand == b'+' {
        (reg_left, reg_right)
    } else {
        (reg_right, reg_left)
    };
    let location2 = if reg_start == reg_end {
        reg_start.to_string()
    } else {
        format!("{reg_start}-{reg_end}")
    };

    // Frameshift (exact AnnotSV-write.tcl lines 632-664 & 882-888)
    let frameshift = match sv.sv_type_norm {
        "DEL" | "DUP" => {
            if hit.ov_cds_len == 0 {
                "NA"
            } else if hit.ov_cds_len % 3 == 0 {
                "no"
            } else {
                "yes"
            }
        }
        "INS" => {
            // AnnotSV-write.tcl line 884 checks `![regexp "exon" $location2]` -> always "NA"
            if location2.contains("exon") {
                if let Ok(l) = sv.svlen_str.parse::<i64>() {
                    if l % 3 == 0 { "NA" } else { "yes" }
                } else {
                    "NA"
                }
            } else {
                "NA"
            }
        }
        _ => "NA",
    };

    let intersect_start = sv_left.max(tx_left);
    let intersect_end = sv_right.min(tx_right);
    (
        location,
        location2,
        dist_ss,
        ss_type,
        frameshift,
        intersect_start,
        intersect_end,
    )
}

fn query_closest_genes(
    db: &AnnotSvDb,
    chrom: usize,
    sv_left: i64,
    sv_right: i64,
    overlapped: &[&str],
) -> (String, String) {
    let win_left = (sv_left - 5_000_000).max(0);
    let mut left_genes: Vec<&str> = Vec::new();
    let mut seen_l: FxHashSet<&str> = FxHashSet::default();
    db.genes.index.for_each_overlap(chrom, win_left, sv_left, |iv| {
        let g = iv.val.gene_name.as_str();
        if seen_l.insert(g) {
            left_genes.push(g);
        }
    });
    let closest_left = left_genes
        .into_iter()
        .rev()
        .find(|g| !overlapped.contains(g))
        .unwrap_or("")
        .to_string();

    let win_right = sv_right + 5_000_000;
    let mut closest_right = String::new();
    db.genes.index.any_overlap(chrom, sv_right, win_right, |iv| {
        let g = iv.val.gene_name.as_str();
        if !overlapped.contains(&g) {
            closest_right = g.to_string();
            return true;
        }
        false
    });

    (closest_left, closest_right)
}

fn query_cytoband(db: &AnnotSvDb, chrom: usize, start: i64, end: i64) -> String {
    let Some(ref idx) = db.cytoband else {
        return String::new();
    };
    let mut bands: Vec<&str> = Vec::new();
    idx.for_each_overlap(chrom, start, end, |iv| {
        bands.push(iv.val.as_str());
    });
    let uniq = dedup_preserve_order(bands);
    match uniq.len() {
        0 => String::new(),
        1 => uniq[0].to_string(),
        _ => format!("{}-{}", uniq[0], uniq[uniq.len() - 1]),
    }
}

/// Fast short-circuiting check equivalent to `!query_re_gene(...).is_empty()` for Section 1 ranking.
fn has_any_re_gene(
    db: &AnnotSvDb,
    chrom: usize,
    start: i64,
    end: i64,
    global_overlapped_genes: &FxHashSet<String>,
    re_select1: bool,
    re_select2: bool,
) -> bool {
    for track in &db.re_tracks {
        let found = track.index.any_overlap(chrom, start, end, |iv| {
            for &gid in track.genes(iv.val) {
                let g = track.gene_name(gid);
                if re_select2 && global_overlapped_genes.contains(g) {
                    continue;
                }
                if !re_select1
                    || db.hi_by_gene.get(g).is_some_and(|v| v == "3")
                    || db.ts_by_gene.get(g).is_some_and(|v| v == "3")
                    || db.morbid_genes.contains_key(g)
                {
                    return true;
                }
            }
            false
        });
        if found {
            return true;
        }
    }
    false
}

fn query_re_gene(
    db: &AnnotSvDb,
    chrom: usize,
    start: i64,
    end: i64,
    global_overlapped_genes: &FxHashSet<String>,
    re_select1: bool,
    re_select2: bool,
) -> String {
    let mut gene_dbs: FxHashMap<&str, BTreeSet<&str>> = FxHashMap::default();
    for track in &db.re_tracks {
        track.index.for_each_overlap(chrom, start, end, |iv| {
            let dbname = track.db_name(iv.val);
            for &gid in track.genes(iv.val) {
                let g = track.gene_name(gid);
                gene_dbs.entry(g).or_default().insert(dbname);
            }
        });
    }
    if gene_dbs.is_empty() {
        return String::new();
    }
    let mut genes: Vec<&str> = gene_dbs.keys().copied().collect();
    genes.sort_unstable();

    let mut items: Vec<String> = Vec::new();
    for g in genes {
        if re_select2 && global_overlapped_genes.contains(g) {
            continue;
        }
        let mut anns: Vec<String> = Vec::new();
        if re_select1 {
            if db.hi_by_gene.get(g).is_some_and(|v| v == "3") {
                anns.push("HI=3".to_string());
            }
            if db.ts_by_gene.get(g).is_some_and(|v| v == "3") {
                anns.push("TS=3".to_string());
            }
            if db.morbid_genes.contains_key(g) {
                anns.push("morbid".to_string());
            }
            if anns.is_empty() {
                continue;
            }
        } else {
            if let Some(hi) = db.hi_by_gene.get(g) {
                if !hi.is_empty() {
                    anns.push(format!("HI={hi}"));
                }
            }
            if let Some(ts) = db.ts_by_gene.get(g) {
                if !ts.is_empty() {
                    anns.push(format!("TS={ts}"));
                }
            }
            if db.morbid_genes.contains_key(g) {
                anns.push("morbid".to_string());
            }
        }
        let dbs: Vec<&str> = gene_dbs[g].iter().copied().collect();
        anns.push(format!("RE={}", dbs.join("+")));
        items.push(format!("{g} ({})", anns.join("/")));
    }

    if items.len() > 50 {
        format!("{}...", items[..50].join(";"))
    } else {
        items.join(";")
    }
}

fn query_patho_one(
    idx: &IntervalIndex<PathogenicSv>,
    chrom: usize,
    start: i64,
    end: i64,
) -> (String, String, String, String) {
    let mut phens = BTreeSet::new();
    let mut hpos = BTreeSet::new();
    let mut sources = BTreeSet::new();
    // Sort raw 0-based BED coords BEFORE +1 BED->VCF conversion (matches AnnotSV-pathogenicsv.tcl:628
    // `lsort -unique` followed by AnnotSV-write.tcl:1614 `switchAllCoordinatesFromBEDtoVCFinLine`).
    let mut raw_coords = BTreeSet::new();
    idx.for_each_contained(chrom, start, end, |iv| {
        let v = &iv.val;
        if !v.phen.is_empty() {
            phens.insert(v.phen.as_str());
        }
        if !v.hpo.is_empty() {
            for h in v.hpo.split(' ') {
                if !h.is_empty() {
                    hpos.insert(h);
                }
            }
        }
        sources.insert(v.source.as_str());
        raw_coords.insert(v.coord.as_str());
    });
    if raw_coords.is_empty() {
        return (String::new(), String::new(), String::new(), String::new());
    }
    let coords: Vec<String> = raw_coords.into_iter().map(bed_coord_to_vcf).collect();
    (
        phens.into_iter().collect::<Vec<_>>().join(";"),
        hpos.into_iter().collect::<Vec<_>>().join(";"),
        sources.into_iter().collect::<Vec<_>>().join(";"),
        coords.join(";"),
    )
}

#[inline]
fn is_po_patho_hit(v: &PathogenicSv, start: i64, end: i64, sv_min_size: i64) -> Option<f64> {
    let (Some(sp), Some(ep)) = (v.coord_start, v.coord_end) else {
        return None;
    };
    let len_p = ep - sp;
    if len_p < sv_min_size {
        return None;
    }
    let po_s = start.max(sp);
    let po_e = end.min(ep);
    let denom = if len_p == 0 { 1 } else { len_p };
    let pct_val = (po_e - po_s) as f64 * 100.0 / denom as f64;
    if (99.99..=100.01).contains(&pct_val) && format!("{pct_val:.2}") == "100.00" {
        return None;
    }
    Some(pct_val)
}

fn has_po_patho_one(
    idx: &IntervalIndex<PathogenicSv>,
    chrom: usize,
    start: i64,
    end: i64,
    sv_min_size: i64,
) -> bool {
    idx.any_overlap(chrom, start, end, |iv| {
        !iv.val.coord.is_empty() && is_po_patho_hit(&iv.val, start, end, sv_min_size).is_some()
    })
}

fn query_po_patho_one(
    idx: &IntervalIndex<PathogenicSv>,
    chrom: usize,
    start: i64,
    end: i64,
    sv_min_size: i64,
    fix_upstream_bugs: bool,
) -> (String, String, String, String, String) {
    let mut phens = BTreeSet::new();
    let mut hpos = BTreeSet::new();
    let mut sources: Vec<&str> = Vec::new();
    let mut coords: Vec<String> = Vec::new();
    let mut pcts: Vec<String> = Vec::new();

    idx.for_each_overlap(chrom, start, end, |iv| {
        let v = &iv.val;
        let Some(pct_val) = is_po_patho_hit(v, start, end, sv_min_size) else {
            return;
        };
        let pct_str = format!("{pct_val:.2}");
        if pct_str == "100.00" {
            return;
        }
        if !v.phen.is_empty() {
            phens.insert(v.phen.as_str());
        }
        if fix_upstream_bugs && !v.hpo.is_empty() {
            for h in v.hpo.split(' ') {
                if !h.is_empty() {
                    hpos.insert(h);
                }
            }
        }
        sources.push(v.source.as_str());
        coords.push(bed_coord_to_vcf(&v.coord));
        pcts.push(pct_str);
    });

    if coords.is_empty() {
        return (
            String::new(),
            String::new(),
            String::new(),
            String::new(),
            String::new(),
        );
    }
    let hpo_str = if fix_upstream_bugs {
        hpos.into_iter().collect::<Vec<_>>().join(";")
    } else {
        // Exact AnnotSV 3.5.10 parity (AnnotSV-pathogenicsv.tcl line 752 typo:
        // checks `info exists L_poPathogenic_hpo` instead of `L_po_pathogenic_hpo`, so always "").
        String::new()
    };
    (
        phens.into_iter().collect::<Vec<_>>().join(";"),
        hpo_str,
        sources.join(";"),
        coords.join(";"),
        pcts.join(";"),
    )
}

fn query_patho_snvindel(db: &AnnotSvDb, chrom: usize, start: i64, end: i64) -> (String, String) {
    let mut cnt = 0usize;
    let mut phens = BTreeSet::new();
    db.patho_snvindel
        .index
        .for_each_contained(chrom, start, end, |iv| {
            cnt += 1;
            let phen = db.patho_snvindel.phen(iv.val);
            for p in phen.split('|') {
                if !p.is_empty() {
                    phens.insert(p);
                }
            }
        });
    if cnt == 0 {
        (String::new(), String::new())
    } else {
        (
            cnt.to_string(),
            phens.into_iter().collect::<Vec<_>>().join(";"),
        )
    }
}

fn query_benign_one(
    track: &BenignTrack,
    chrom: usize,
    start: i64,
    end: i64,
) -> (String, String, String) {
    let mut sources = BTreeSet::new();
    let mut coords: Vec<String> = Vec::new();
    let mut best_af: Option<(f64, &str)> = None;

    track.index.for_each_covering(chrom, start, end, |iv| {
        let v = &iv.val;
        sources.insert(track.source(v));
        coords.push(bed_coord_to_vcf(track.coord(v)));
        if let Some(af) = track.af_val(v) {
            if best_af.as_ref().is_none_or(|(cur, _)| af > *cur) {
                best_af = Some((af, track.af_str(v)));
            }
        }
    });
    if coords.is_empty() {
        return (String::new(), String::new(), String::new());
    }
    (
        sources.into_iter().collect::<Vec<_>>().join(";"),
        coords.join(";"),
        best_af.map(|(_, s)| s.to_string()).unwrap_or_default(),
    )
}

/// Fast short-circuiting check returning `(has_all_g, has_some_g)` matching `query_po_benign_one`.
fn has_po_benign_flags(
    track: &BenignTrack,
    gene_map: &FxHashMap<String, Vec<String>>,
    chrom: usize,
    start: i64,
    end: i64,
    sv_genes: &[&str],
    fix_upstream_bugs: bool,
) -> (bool, bool) {
    if !fix_upstream_bugs {
        let has_some = track.index.any_overlap(chrom, start, end, |_| true);
        return (false, has_some);
    }
    let mut has_all = false;
    let mut has_some = false;
    track.index.any_overlap(chrom, start, end, |iv| {
        let coord = track.coord(&iv.val);
        let is_all_g = if !sv_genes.is_empty() {
            gene_map.get(coord).is_some_and(|b_genes| {
                sv_genes.iter().all(|g| b_genes.iter().any(|bg| bg == g))
            })
        } else {
            false
        };
        if !coord.is_empty() {
            if is_all_g {
                has_all = true;
            } else {
                has_some = true;
            }
        }
        has_all && has_some
    });
    (has_all, has_some)
}

#[allow(clippy::too_many_arguments)]
fn query_po_benign_one(
    track: &BenignTrack,
    gene_map: &FxHashMap<String, Vec<String>>,
    chrom: usize,
    start: i64,
    end: i64,
    sv_genes: &[&str],
    coord_mult: usize,
    fix_upstream_bugs: bool,
) -> (String, String, String, String) {
    let fmt_cap20 = |v: &[&str]| -> String {
        if v.is_empty() {
            String::new()
        } else if v.len() > 20 {
            format!("{}...", v[..20].join(";"))
        } else {
            v.join(";")
        }
    };
    let fmt_cap20_s = |v: &[String]| -> String {
        if v.is_empty() {
            String::new()
        } else if v.len() > 20 {
            format!("{}...", v[..20].join(";"))
        } else {
            v.join(";")
        }
    };

    if fix_upstream_bugs {
        // Intended AnnotSV algorithm: properly separate benign SVs covering all genes of the
        // query SV (allG) from partial gene overlaps (someG), without duplicate-coordinate inflation.
        let mut all_src: Vec<&str> = Vec::new();
        let mut all_coord: Vec<String> = Vec::new();
        let mut some_src: Vec<&str> = Vec::new();
        let mut some_coord: Vec<String> = Vec::new();
        track.index.for_each_overlap(chrom, start, end, |iv| {
            let v = &iv.val;
            let coord = track.coord(v);
            let is_all_g = if !sv_genes.is_empty() {
                gene_map.get(coord).is_some_and(|b_genes| {
                    sv_genes.iter().all(|g| b_genes.iter().any(|bg| bg == g))
                })
            } else {
                false
            };
            if is_all_g {
                if all_src.len() <= 20 {
                    all_src.push(track.source(v));
                    all_coord.push(bed_coord_to_vcf(coord));
                }
            } else if some_src.len() <= 20 {
                some_src.push(track.source(v));
                some_coord.push(bed_coord_to_vcf(coord));
            }
        });
        return (
            fmt_cap20(&all_src),
            fmt_cap20_s(&all_coord),
            fmt_cap20(&some_src),
            fmt_cap20_s(&some_coord),
        );
    }

    // Exact AnnotSV 3.5.10 parity (AnnotSV-benignsv.tcl lines 1720, 1749 & 1763)
    let mut base_entries: Vec<String> = Vec::new();
    track.index.any_overlap(chrom, start, end, |iv| {
        let v = &iv.val;
        base_entries.push(format!(
            "{} {}",
            bed_coord_to_vcf(track.coord(v)),
            track.source(v)
        ));
        base_entries.len() >= 42
    });
    if base_entries.is_empty() {
        return (String::new(), String::new(), String::new(), String::new());
    }

    let mut entries: Vec<&str> = Vec::with_capacity((base_entries.len() * coord_mult).min(42));
    'outer: for _ in 0..coord_mult {
        for e in &base_entries {
            entries.push(e.as_str());
            if entries.len() >= 42 {
                break 'outer;
            }
        }
    }

    let mut some_coord: Vec<&str> = Vec::new();
    let mut some_src: Vec<&str> = Vec::new();
    let mut i = 0;
    while i < entries.len() {
        some_coord.push(entries[i]);
        if i + 1 < entries.len() {
            some_src.push(entries[i + 1]);
        } else {
            some_src.push("");
        }
        i += 2;
    }

    (
        String::new(),
        String::new(),
        fmt_cap20(&some_src),
        fmt_cap20(&some_coord),
    )
}

fn query_breakpoint_tracks(
    db: &AnnotSvDb,
    chrom: usize,
    chrom_str: &str,
    bp: i64,
) -> Result<(String, String, String, String, String, String, String)> {
    let w_start = (bp - 100).max(0);
    let w_end = (bp + 100).max(0);

    let gc = match db.fasta_gc.as_ref() {
        Some(f) => f.gc_breakpoint_str(chrom, bp)?,
        None => String::new(),
    };

    let (rep_c, rep_t) = if let Some(ref track) = db.repeats {
        let mut cs = Vec::new();
        let mut ts = Vec::new();
        track.index.for_each_overlap(chrom, w_start, w_end, |iv| {
            cs.push(format!("{chrom_str}:{}-{}", iv.start as i64 + 1, iv.end));
            ts.push(track.repeat_type(iv.val));
        });
        (cs.join(";"), ts.join(";"))
    } else {
        (String::new(), String::new())
    };

    let gap = if let Some(ref idx) = db.gaps {
        let mut cs = Vec::new();
        idx.for_each_overlap(chrom, w_start, w_end, |iv| {
            cs.push(bed_coord_to_vcf(&iv.val));
        });
        cs.join(";")
    } else {
        String::new()
    };

    let segdup = if let Some(ref idx) = db.segdups {
        let mut cs = Vec::new();
        idx.for_each_overlap(chrom, w_start, w_end, |iv| {
            cs.push(bed_coord_to_vcf(&iv.val));
        });
        cs.join(";")
    } else {
        String::new()
    };

    let (bl_c, bl_ch) = if let Some(ref idx) = db.blacklist {
        let mut cs = Vec::new();
        let mut chs = Vec::new();
        idx.for_each_overlap(chrom, w_start, w_end, |iv| {
            cs.push(bed_coord_to_vcf(&iv.val.coord));
            chs.push(iv.val.characteristics.as_str());
        });
        (cs.join(";"), chs.join(";"))
    } else {
        (String::new(), String::new())
    };

    Ok((gc, rep_c, rep_t, gap, segdup, bl_c, bl_ch))
}

fn is_tcl_decimal_score(s: &str) -> bool {
    // Matches AnnotSV-write.tcl line 1140: ^(-)?[0-9]+\.[0-9]+(e[-+][0-9]+)?$
    let b = s.as_bytes();
    if b.is_empty() {
        return false;
    }
    let mut i = 0;
    if b[i] == b'-' {
        i += 1;
    }
    let d1 = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    if i == d1 || i >= b.len() || b[i] != b'.' {
        return false;
    }
    i += 1;
    let d2 = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    if i == d2 {
        return false;
    }
    if i == b.len() {
        return true;
    }
    if b[i] == b'e' && i + 2 < b.len() && (b[i + 1] == b'-' || b[i + 1] == b'+') {
        i += 2;
        let d3 = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        return i > d3 && i == b.len();
    }
    false
}

fn append_gene_tables_split(out: &mut String, tables: &[GeneTable], gene: &str) {
    for t in tables {
        if let Some(vals) = t.rows.get(gene) {
            for v in vals {
                out.push('\t');
                out.push_str(v);
            }
        } else {
            for _ in 0..t.cols.len() {
                out.push('\t');
            }
        }
    }
}

fn append_gene_tables_full(
    out: &mut String,
    tables: &[GeneTable],
    genes: &[&str],
    fix_upstream_bugs: bool,
) {
    if genes.is_empty() {
        for t in tables {
            for _ in 0..t.cols.len() {
                out.push('\t');
            }
        }
        return;
    }
    for t in tables {
        for c in 0..t.cols.len() {
            out.push('\t');
            // Collect non-empty per-gene values (exact AnnotSV-write.tcl lines 1111-1163)
            let mut vals: Vec<&str> = Vec::new();
            for &g in genes {
                if let Some(row) = t.rows.get(g) {
                    let v = row[c].as_str();
                    if !v.is_empty() {
                        vals.push(v);
                    }
                }
            }
            if vals.is_empty() {
                continue;
            }
            match t.agg {
                GeneTableAgg::ClinGen => {
                    let mut best = "";
                    for &v in &vals {
                        if !fix_upstream_bugs {
                            // Matches AnnotSV-write.tcl line 1117 quirk: `set max ""` inside foreach loop
                            best = "";
                        }
                        if v == "3" {
                            best = "3";
                            break;
                        } else if v == "2" {
                            best = "2";
                        } else if v == "1" && best != "2" {
                            best = "1";
                        }
                    }
                    out.push_str(best);
                }
                GeneTableAgg::OmimId => {
                    for (i, &v) in vals.iter().enumerate() {
                        if i > 0 {
                            out.push(';');
                        }
                        out.push_str(v);
                    }
                }
                GeneTableAgg::Morbid => {
                    if vals.iter().any(|v| v.contains("yes")) {
                        out.push_str("yes");
                    }
                }
                GeneTableAgg::LoeufAndScores => {
                    // Column 0 is LOEUF_bin (single digit 0..9 -> min), cols 1..2 are float scores (max)
                    if c == 0 {
                        let mut min_v: Option<&str> = None;
                        let mut ok = true;
                        for &v in &vals {
                            if v.len() == 1 && v.as_bytes()[0].is_ascii_digit() {
                                if min_v.is_none_or(|m| v < m) {
                                    min_v = Some(v);
                                }
                            } else {
                                ok = false;
                            }
                        }
                        if ok {
                            if let Some(m) = min_v {
                                out.push_str(m);
                            }
                        }
                    } else {
                        let mut best: Option<(f64, &str)> = None;
                        let mut ok = true;
                        for &v in &vals {
                            if is_tcl_decimal_score(v) {
                                if let Ok(f) = v.parse::<f64>() {
                                    if best.is_none_or(|(bf, _)| f > bf) {
                                        best = Some((f, v));
                                    }
                                }
                            } else {
                                ok = false;
                            }
                        }
                        if ok {
                            if let Some((_, s)) = best {
                                out.push_str(s);
                            }
                        }
                    }
                }
                GeneTableAgg::FloatScores => {
                    let mut best: Option<(f64, &str)> = None;
                    let mut ok = true;
                    for &v in &vals {
                        if is_tcl_decimal_score(v) {
                            if let Ok(f) = v.parse::<f64>() {
                                if best.is_none_or(|(bf, _)| f > bf) {
                                    best = Some((f, v));
                                }
                            }
                        } else {
                            ok = false;
                        }
                    }
                    if ok {
                        if let Some((_, s)) = best {
                            out.push_str(s);
                        }
                    }
                }
                GeneTableAgg::NoneOnFull => {}
            }
        }
    }
}

pub fn build_header(db: &AnnotSvDb, vcf: &ParsedVcf, sv_input_info: bool) -> String {
    let mut cols: Vec<String> = vec![
        "AnnotSV_ID".into(),
        "SV_chrom".into(),
        "SV_start".into(),
        "SV_end".into(),
        "SV_length".into(),
    ];
    match &vcf.kind {
        InputKind::Vcf {
            has_format,
            sample_names,
        } => {
            cols.push("SV_type".into());
            cols.push("Samples_ID".into());
            if sv_input_info {
                for c in ["ID", "REF", "ALT", "QUAL", "FILTER", "INFO"] {
                    cols.push(c.into());
                }
            } else {
                // Exact AnnotSV 3.5.10 -SVinputInfo 0: drops ID, QUAL, FILTER, INFO; keeps REF, ALT, FORMAT, samples
                cols.push("REF".into());
                cols.push("ALT".into());
            }
            if *has_format {
                cols.push("FORMAT".into());
                cols.extend(sample_names.iter().cloned());
            }
        }
        InputKind::Bed {
            extra_headers,
            has_svt_col,
        } => {
            if sv_input_info {
                cols.extend(extra_headers.iter().cloned());
            } else {
                if *has_svt_col {
                    cols.push("SV_type".into());
                }
                cols.push("Samples_ID".into());
            }
        }
    }
    cols.push("Annotation_mode".into());
    if db.cytoband.is_some() {
        cols.push("CytoBand".into());
    }
    for c in [
        "Gene_name",
        "Closest_left",
        "Closest_right",
        "Gene_count",
        "Tx",
        "Tx_version",
        "Tx_start",
        "Tx_end",
        "Overlapped_tx_length",
        "Overlapped_CDS_length",
        "Overlapped_CDS_percent",
        "Frameshift",
        "Exon_count",
        "Location",
        "Location2",
        "Dist_nearest_SS",
        "Nearest_SS_type",
        "Intersect_start",
        "Intersect_end",
        "RE_gene",
        "P_gain_phen",
        "P_gain_hpo",
        "P_gain_source",
        "P_gain_coord",
        "P_loss_phen",
        "P_loss_hpo",
        "P_loss_source",
        "P_loss_coord",
        "P_ins_phen",
        "P_ins_hpo",
        "P_ins_source",
        "P_ins_coord",
    ] {
        cols.push(c.into());
    }
    if db.has_patho_inv {
        for c in ["P_inv_phen", "P_inv_hpo", "P_inv_source", "P_inv_coord"] {
            cols.push(c.into());
        }
    }
    for c in [
        "po_P_gain_phen",
        "po_P_gain_hpo",
        "po_P_gain_source",
        "po_P_gain_coord",
        "po_P_gain_percent",
        "po_P_loss_phen",
        "po_P_loss_hpo",
        "po_P_loss_source",
        "po_P_loss_coord",
        "po_P_loss_percent",
        "P_snvindel_nb",
        "P_snvindel_phen",
        "B_gain_source",
        "B_gain_coord",
        "B_gain_AFmax",
        "B_loss_source",
        "B_loss_coord",
        "B_loss_AFmax",
        "B_ins_source",
        "B_ins_coord",
        "B_ins_AFmax",
        "B_inv_source",
        "B_inv_coord",
        "B_inv_AFmax",
        "po_B_gain_allG_source",
        "po_B_gain_allG_coord",
        "po_B_gain_someG_source",
        "po_B_gain_someG_coord",
        "po_B_loss_allG_source",
        "po_B_loss_allG_coord",
        "po_B_loss_someG_source",
        "po_B_loss_someG_coord",
    ] {
        cols.push(c.into());
    }
    if db.fasta_gc.is_some() {
        cols.push("GC_content_left".into());
        cols.push("GC_content_right".into());
    }
    if db.repeats.is_some() {
        for c in [
            "Repeat_coord_left",
            "Repeat_type_left",
            "Repeat_coord_right",
            "Repeat_type_right",
        ] {
            cols.push(c.into());
        }
    }
    if db.gaps.is_some() {
        cols.push("Gap_left".into());
        cols.push("Gap_right".into());
    }
    if db.segdups.is_some() {
        cols.push("SegDup_left".into());
        cols.push("SegDup_right".into());
    }
    if db.blacklist.is_some() {
        for c in [
            "ENCODE_blacklist_left",
            "ENCODE_blacklist_characteristics_left",
            "ENCODE_blacklist_right",
            "ENCODE_blacklist_characteristics_right",
        ] {
            cols.push(c.into());
        }
    }
    for t in &db.gene_tables {
        cols.extend(t.cols.iter().cloned());
    }
    cols.push("AnnotSV_ranking_score".into());
    cols.push("AnnotSV_ranking_criteria".into());
    cols.push("ACMG_class".into());
    cols.join("\t")
}

/// Derive `.unannotated.tsv` sidecar path matching AnnotSV's naming convention.
fn unannotated_path_for(out_path: &Path) -> PathBuf {
    let s = out_path.to_string_lossy();
    if let Some(stem) = s
        .strip_suffix(".annotated.tsv.gz")
        .or_else(|| s.strip_suffix(".annotated.tsv.bgz"))
        .or_else(|| s.strip_suffix(".annotated.tsv"))
        .or_else(|| s.strip_suffix(".tsv.gz"))
        .or_else(|| s.strip_suffix(".tsv.bgz"))
        .or_else(|| s.strip_suffix(".tsv"))
    {
        PathBuf::from(format!("{stem}.unannotated.tsv"))
    } else {
        out_path.with_extension("unannotated.tsv")
    }
}

#[inline]
fn write_sv_prefix(out: &mut String, kind: &InputKind, sv: &ParsedSv, sv_input_info: bool) {
    let sv_start_vcf = sv.pos_bed + 1;
    out.push_str(&sv.annotsv_id);
    out.push('\t');
    out.push_str(sv.chrom_str);
    let _ = write!(out, "\t{sv_start_vcf}\t{}\t{}", sv.end_bed, sv.svlen_str);
    match kind {
        InputKind::Vcf { has_format, .. } => {
            out.push('\t');
            out.push_str(&sv.sv_type);
            out.push('\t');
            out.push_str(&sv.samples_id);
            if sv_input_info {
                out.push('\t');
                out.push_str(&sv.id_col);
                out.push('\t');
                out.push_str(&sv.ref_col);
                out.push('\t');
                out.push_str(&sv.alt_col);
                out.push('\t');
                out.push_str(&sv.qual_filter_info);
            } else {
                out.push('\t');
                out.push_str(&sv.ref_col);
                out.push('\t');
                out.push_str(&sv.alt_col);
            }
            if *has_format {
                out.push('\t');
                out.push_str(&sv.format_and_samples);
            }
        }
        InputKind::Bed { has_svt_col, .. } => {
            if sv_input_info {
                if !sv.format_and_samples.is_empty() {
                    out.push('\t');
                    out.push_str(&sv.format_and_samples);
                }
            } else {
                if *has_svt_col {
                    out.push('\t');
                    out.push_str(&sv.sv_type);
                }
                out.push('\t');
                out.push_str(&sv.samples_id);
            }
        }
    }
}

#[inline]
fn lookup_gene_col<'a>(db: &'a AnnotSvDb, loc: Option<(usize, usize)>, gene: &str) -> &'a str {
    let Some((t_idx, c_idx)) = loc else {
        return "";
    };
    db.gene_tables[t_idx]
        .rows
        .get(gene)
        .and_then(|r| r.get(c_idx))
        .map(|s| s.as_str())
        .unwrap_or("")
}

struct RankedSv {
    sv_idx: usize,
    sort_score: f64, // -99.0 when unranked
    bed_order: usize,
    rank: RankOutput,
}

#[allow(clippy::too_many_arguments)]
fn format_sv_into(
    out: &mut String,
    db: &AnnotSvDb,
    vcf: &ParsedVcf,
    sv: &ParsedSv,
    hits: &[BestTxHit<'_>],
    rank: &RankOutput,
    opts: AnnotateOptions,
    any_sv_overlaps_gene: bool,
    global_overlapped_genes: &FxHashSet<String>,
    coord_mult: &FxHashMap<(usize, i64, i64), usize>,
) -> Result<(usize, usize)> {
    let emit_full = matches!(opts.annotation_mode, AnnotationMode::Both | AnnotationMode::Full);
    let emit_split = matches!(opts.annotation_mode, AnnotationMode::Both | AnnotationMode::Split);
    let mut full_rows = 0usize;
    let mut split_rows = 0usize;

    if emit_full {
        let sv_gene_names: Vec<&str> = hits.iter().map(|h| h.tx.gene_name.as_str()).collect();
        let nb_genes = sv_gene_names.len();
        let full_cyto = query_cytoband(db, sv.chrom_id, sv.pos_bed, sv.end_bed);
        let (closest_l, closest_r) =
            query_closest_genes(db, sv.chrom_id, sv.pos_bed, sv.end_bed, &sv_gene_names);
        // Upstream AnnotSV-genes.tcl:354-367 returns early before regulatoryElementsAnnotation
        // when zero SVs in the entire file overlap any gene; gated behind !fix_upstream_bugs.
        let re_gene = if !opts.fix_upstream_bugs && !any_sv_overlaps_gene {
            String::new()
        } else {
            query_re_gene(
                db,
                sv.chrom_id,
                sv.pos_bed,
                sv.end_bed,
                global_overlapped_genes,
                opts.re_select1,
                opts.re_select2,
            )
        };

        let p_gain = query_patho_one(&db.patho_gain, sv.chrom_id, sv.pos_bed, sv.end_bed);
        let p_loss = query_patho_one(&db.patho_loss, sv.chrom_id, sv.pos_bed, sv.end_bed);
        let p_ins = query_patho_one(&db.patho_ins, sv.chrom_id, sv.pos_bed, sv.end_bed);
        let p_inv = if db.has_patho_inv {
            Some(query_patho_one(
                &db.patho_inv,
                sv.chrom_id,
                sv.pos_bed,
                sv.end_bed,
            ))
        } else {
            None
        };
        let po_p_gain = query_po_patho_one(
            &db.patho_gain,
            sv.chrom_id,
            sv.pos_bed,
            sv.end_bed,
            opts.sv_min_size,
            opts.fix_upstream_bugs,
        );
        let po_p_loss = query_po_patho_one(
            &db.patho_loss,
            sv.chrom_id,
            sv.pos_bed,
            sv.end_bed,
            opts.sv_min_size,
            opts.fix_upstream_bugs,
        );
        let p_snv_full = query_patho_snvindel(db, sv.chrom_id, sv.pos_bed, sv.end_bed);

        let b_gain = query_benign_one(&db.benign_gain, sv.chrom_id, sv.pos_bed, sv.end_bed);
        let b_loss = query_benign_one(&db.benign_loss, sv.chrom_id, sv.pos_bed, sv.end_bed);
        let b_ins = query_benign_one(&db.benign_ins, sv.chrom_id, sv.pos_bed, sv.end_bed);
        let b_inv = query_benign_one(&db.benign_inv, sv.chrom_id, sv.pos_bed, sv.end_bed);

        let mult = if opts.fix_upstream_bugs {
            1
        } else {
            coord_mult[&(sv.chrom_id, sv.pos_bed, sv.end_bed)]
        };
        let po_b_gain = query_po_benign_one(
            &db.benign_gain,
            &db.benign_gain_genes,
            sv.chrom_id,
            sv.pos_bed,
            sv.end_bed,
            &sv_gene_names,
            mult,
            opts.fix_upstream_bugs,
        );
        let po_b_loss = query_po_benign_one(
            &db.benign_loss,
            &db.benign_loss_genes,
            sv.chrom_id,
            sv.pos_bed,
            sv.end_bed,
            &sv_gene_names,
            mult,
            opts.fix_upstream_bugs,
        );

        let bp_l = query_breakpoint_tracks(db, sv.chrom_id, sv.chrom_str, sv.pos_bed)?;
        let bp_r = query_breakpoint_tracks(db, sv.chrom_id, sv.chrom_str, sv.end_bed)?;

        write_sv_prefix(out, &vcf.kind, sv, opts.sv_input_info);
        out.push_str("\tfull");
        if db.cytoband.is_some() {
            out.push('\t');
            out.push_str(&full_cyto);
        }
        out.push('\t');
        for (i, &g) in sv_gene_names.iter().enumerate() {
            if i > 0 {
                out.push(';');
            }
            out.push_str(g);
        }
        out.push('\t');
        out.push_str(&closest_l);
        out.push('\t');
        out.push_str(&closest_r);
        let _ = write!(out, "\t{nb_genes}");
        // Tx..Intersect_end (15 empty cols on full row!)
        out.push_str("\t\t\t\t\t\t\t\t\t\t\t\t\t\t\t");
        out.push('\t');
        out.push_str(&re_gene);
        // P_gain, P_loss, P_ins, [P_inv]
        for p in [&p_gain, &p_loss, &p_ins] {
            out.push('\t'); out.push_str(&p.0);
            out.push('\t'); out.push_str(&p.1);
            out.push('\t'); out.push_str(&p.2);
            out.push('\t'); out.push_str(&p.3);
        }
        if let Some(ref pi) = p_inv {
            out.push('\t'); out.push_str(&pi.0);
            out.push('\t'); out.push_str(&pi.1);
            out.push('\t'); out.push_str(&pi.2);
            out.push('\t'); out.push_str(&pi.3);
        }
        // po_P_gain, po_P_loss
        for po in [&po_p_gain, &po_p_loss] {
            out.push('\t'); out.push_str(&po.0);
            out.push('\t'); out.push_str(&po.1);
            out.push('\t'); out.push_str(&po.2);
            out.push('\t'); out.push_str(&po.3);
            out.push('\t'); out.push_str(&po.4);
        }
        // P_snvindel
        out.push('\t'); out.push_str(&p_snv_full.0);
        out.push('\t'); out.push_str(&p_snv_full.1);
        // B_gain, B_loss, B_ins, B_inv
        for b in [&b_gain, &b_loss, &b_ins, &b_inv] {
            out.push('\t'); out.push_str(&b.0);
            out.push('\t'); out.push_str(&b.1);
            out.push('\t'); out.push_str(&b.2);
        }
        // po_B_gain, po_B_loss
        for po in [&po_b_gain, &po_b_loss] {
            out.push('\t'); out.push_str(&po.0);
            out.push('\t'); out.push_str(&po.1);
            out.push('\t'); out.push_str(&po.2);
            out.push('\t'); out.push_str(&po.3);
        }
        // Breakpoint tracks
        if db.fasta_gc.is_some() {
            out.push('\t'); out.push_str(&bp_l.0);
            out.push('\t'); out.push_str(&bp_r.0);
        }
        if db.repeats.is_some() {
            out.push('\t'); out.push_str(&bp_l.1);
            out.push('\t'); out.push_str(&bp_l.2);
            out.push('\t'); out.push_str(&bp_r.1);
            out.push('\t'); out.push_str(&bp_r.2);
        }
        if db.gaps.is_some() {
            out.push('\t'); out.push_str(&bp_l.3);
            out.push('\t'); out.push_str(&bp_r.3);
        }
        if db.segdups.is_some() {
            out.push('\t'); out.push_str(&bp_l.4);
            out.push('\t'); out.push_str(&bp_r.4);
        }
        if db.blacklist.is_some() {
            out.push('\t'); out.push_str(&bp_l.5);
            out.push('\t'); out.push_str(&bp_l.6);
            out.push('\t'); out.push_str(&bp_r.5);
            out.push('\t'); out.push_str(&bp_r.6);
        }
        append_gene_tables_full(out, &db.gene_tables, &sv_gene_names, opts.fix_upstream_bugs);
        out.push('\t');
        out.push_str(&rank.score_str);
        out.push('\t');
        out.push_str(&rank.criteria);
        out.push('\t');
        out.push_str(rank.acmg_class);
        out.push('\n');
        full_rows = 1;
    }

    if emit_split {
        for hit in hits {
            let (loc, loc2, dist_ss, ss_type, fs, is_start, is_end) =
                compute_gene_impact(db, sv, hit);
            let s_cyto = query_cytoband(db, sv.chrom_id, is_start, is_end);
            let sp_gain = query_patho_one(&db.patho_gain, sv.chrom_id, is_start, is_end);
            let sp_loss = query_patho_one(&db.patho_loss, sv.chrom_id, is_start, is_end);
            let sp_ins = query_patho_one(&db.patho_ins, sv.chrom_id, is_start, is_end);
            let sp_inv = if db.has_patho_inv {
                Some(query_patho_one(
                    &db.patho_inv,
                    sv.chrom_id,
                    is_start,
                    is_end,
                ))
            } else {
                None
            };
            let sp_snv = query_patho_snvindel(db, sv.chrom_id, is_start, is_end);
            let sb_gain = query_benign_one(&db.benign_gain, sv.chrom_id, is_start, is_end);
            let sb_loss = query_benign_one(&db.benign_loss, sv.chrom_id, is_start, is_end);
            let sb_ins = query_benign_one(&db.benign_ins, sv.chrom_id, is_start, is_end);
            let sb_inv = query_benign_one(&db.benign_inv, sv.chrom_id, is_start, is_end);
            let tx_ver = db
                .tx_versions
                .get(&hit.tx.tx_name)
                .map(|s| s.as_str())
                .unwrap_or("");

            write_sv_prefix(out, &vcf.kind, sv, opts.sv_input_info);
            out.push_str("\tsplit");
            if db.cytoband.is_some() {
                out.push('\t');
                out.push_str(&s_cyto);
            }
            out.push('\t');
            out.push_str(&hit.tx.gene_name);
            out.push_str("\t\t\t"); // Closest_left, Closest_right, Gene_count empty on split
            out.push('\t');
            out.push_str(&hit.tx.tx_name);
            out.push('\t');
            out.push_str(tx_ver);
            let _ = write!(
                out,
                "\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                hit.tx_start,
                hit.tx_end,
                hit.ov_tx_len,
                hit.ov_cds_len,
                hit.cds_pct,
                fs,
                hit.tx.exon_len,
                loc,
                loc2,
                dist_ss,
                ss_type,
                is_start,
                is_end
            );
            out.push('\t'); // RE_gene empty on split
            for p in [&sp_gain, &sp_loss, &sp_ins] {
                out.push('\t'); out.push_str(&p.0);
                out.push('\t'); out.push_str(&p.1);
                out.push('\t'); out.push_str(&p.2);
                out.push('\t'); out.push_str(&p.3);
            }
            if let Some(ref pi) = sp_inv {
                out.push('\t'); out.push_str(&pi.0);
                out.push('\t'); out.push_str(&pi.1);
                out.push('\t'); out.push_str(&pi.2);
                out.push('\t'); out.push_str(&pi.3);
            }
            // po_P_gain (5) + po_P_loss (5) empty on split
            out.push_str("\t\t\t\t\t\t\t\t\t\t");
            out.push('\t'); out.push_str(&sp_snv.0);
            out.push('\t'); out.push_str(&sp_snv.1);
            for b in [&sb_gain, &sb_loss, &sb_ins, &sb_inv] {
                out.push('\t'); out.push_str(&b.0);
                out.push('\t'); out.push_str(&b.1);
                out.push('\t'); out.push_str(&b.2);
            }
            // po_B_gain (4) + po_B_loss (4) empty on split
            out.push_str("\t\t\t\t\t\t\t\t");
            // Breakpoints empty on split
            if db.fasta_gc.is_some() { out.push_str("\t\t"); }
            if db.repeats.is_some() { out.push_str("\t\t\t\t"); }
            if db.gaps.is_some() { out.push_str("\t\t"); }
            if db.segdups.is_some() { out.push_str("\t\t"); }
            if db.blacklist.is_some() { out.push_str("\t\t\t\t"); }
            append_gene_tables_split(out, &db.gene_tables, &hit.tx.gene_name);
            out.push_str("\t\t\tfull=");
            out.push_str(rank.acmg_class);
            out.push('\n');
            split_rows += 1;
        }
    }

    Ok((full_rows, split_rows))
}

fn compress_gzip_member(raw: &[u8]) -> Result<Vec<u8>> {
    let mut enc = GzEncoder::new(Vec::with_capacity(raw.len() / 4 + 64), Compression::fast());
    enc.write_all(raw)?;
    Ok(enc.finish()?)
}

/// Run the full multi-threaded AnnotSV 3.5.10 annotation + ACMG ranking pipeline in pure Rust
/// using bounded-memory streaming chunks and parallel gzip output compression.
pub fn annotate_all(
    db: &AnnotSvDb,
    vcf: &ParsedVcf,
    opts: AnnotateOptions,
    out_path: &Path,
) -> Result<(usize, usize)> {
    // Pass 1 (parallel): gene overlaps per SV -> also build global overlapped gene set for -REselect2 1
    let per_sv_genes: Vec<Vec<BestTxHit<'_>>> = vcf
        .svs
        .par_iter()
        .map(|sv| find_gene_overlaps(db, sv))
        .collect();

    let mut global_overlapped_genes: FxHashSet<String> = FxHashSet::default();
    let any_sv_overlaps_gene = per_sv_genes.iter().any(|hits| !hits.is_empty());
    if opts.re_select2 {
        for hits in &per_sv_genes {
            for h in hits {
                global_overlapped_genes.insert(h.tx.gene_name.clone());
            }
        }
    }

    // Pre-locate ranking gene-table column locations `(table_idx, col_idx)`
    let mut hi_loc: Option<(usize, usize)> = None;
    let mut morbid_loc: Option<(usize, usize)> = None;
    let mut pli_loc: Option<(usize, usize)> = None;
    let mut ddd_hi_loc: Option<(usize, usize)> = None;
    for (ti, t) in db.gene_tables.iter().enumerate() {
        for (ci, col) in t.cols.iter().enumerate() {
            match col.as_str() {
                "HI" => hi_loc = Some((ti, ci)),
                "OMIM_morbid" => morbid_loc = Some((ti, ci)),
                "GnomAD_pLI" => pli_loc = Some((ti, ci)),
                "DDD_HI_percent" => ddd_hi_loc = Some((ti, ci)),
                _ => {}
            }
        }
    }

    if db.gene_tables.len() >= 3 {
        let mut missing_cols = Vec::new();
        if hi_loc.is_none() {
            missing_cols.push("HI");
        }
        if morbid_loc.is_none() {
            missing_cols.push("OMIM_morbid");
        }
        if pli_loc.is_none() {
            missing_cols.push("GnomAD_pLI");
        }
        if ddd_hi_loc.is_none() {
            missing_cols.push("DDD_HI_percent");
        }
        if !missing_cols.is_empty() {
            eprintln!(
                "[annotsv-rs] WARNING: expected ACMG ranking column(s) [{}] not found in Annotations_Human/Gene-based tables; verify database schema compatibility.",
                missing_cols.join(", ")
            );
        }
    }

    // Pass 2 (parallel, lightweight): compute ACMG ranks + filter by -rankFiltering without
    // materializing any formatted TSV strings in memory.
    let mut ranked: Vec<RankedSv> = vcf
        .svs
        .par_iter()
        .enumerate()
        .filter_map(|(sv_idx, sv)| {
            let hits = &per_sv_genes[sv_idx];
            let rank = if sv.sv_type_norm != "DEL" && sv.sv_type_norm != "DUP" {
                RankOutput {
                    score_opt: None,
                    score_str: String::new(),
                    criteria: String::new(),
                    acmg_class: "NA",
                }
            } else {
                let nb_genes = hits.len();
                let has_re = if nb_genes > 0 || (!opts.fix_upstream_bugs && !any_sv_overlaps_gene) {
                    false
                } else {
                    has_any_re_gene(
                        db,
                        sv.chrom_id,
                        sv.pos_bed,
                        sv.end_bed,
                        &global_overlapped_genes,
                        opts.re_select1,
                        opts.re_select2,
                    )
                };

                let mut full_rank_in = FullRankInput {
                    sv_type_norm: sv.sv_type_norm,
                    nb_genes,
                    re_gene: if has_re { "1" } else { "" },
                    p_loss: false,
                    po_p_loss: false,
                    b_loss: false,
                    po_b_loss_some_g: false,
                    po_b_loss_all_g: false,
                    p_gain: false,
                    po_p_gain: false,
                    b_gain: false,
                    po_b_gain_some_g: false,
                    po_b_gain_all_g: false,
                };

                if sv.section1_rank_only {
                    rank_sv_with_opts(&full_rank_in, &[], opts.fix_upstream_bugs, true)
                } else {
                    let sv_gene_names: Vec<&str> =
                        hits.iter().map(|h| h.tx.gene_name.as_str()).collect();
                    if sv.sv_type_norm == "DEL" {
                        full_rank_in.p_loss = db.patho_loss.any_contained(
                            sv.chrom_id,
                            sv.pos_bed,
                            sv.end_bed,
                            |iv| !iv.val.coord.is_empty(),
                        );
                        full_rank_in.po_p_loss = if full_rank_in.p_loss {
                            false
                        } else {
                            has_po_patho_one(
                                &db.patho_loss,
                                sv.chrom_id,
                                sv.pos_bed,
                                sv.end_bed,
                                opts.sv_min_size,
                            )
                        };
                        full_rank_in.b_loss = db.benign_loss.index.any_covering(
                            sv.chrom_id,
                            sv.pos_bed,
                            sv.end_bed,
                            |iv| !db.benign_loss.coord(&iv.val).is_empty(),
                        );
                        let (all_g, some_g) = has_po_benign_flags(
                            &db.benign_loss,
                            &db.benign_loss_genes,
                            sv.chrom_id,
                            sv.pos_bed,
                            sv.end_bed,
                            &sv_gene_names,
                            opts.fix_upstream_bugs,
                        );
                        full_rank_in.po_b_loss_all_g = all_g;
                        full_rank_in.po_b_loss_some_g = some_g;
                    } else {
                        full_rank_in.p_gain = db.patho_gain.any_contained(
                            sv.chrom_id,
                            sv.pos_bed,
                            sv.end_bed,
                            |iv| !iv.val.coord.is_empty(),
                        );
                        full_rank_in.po_p_gain = if full_rank_in.p_gain {
                            false
                        } else {
                            has_po_patho_one(
                                &db.patho_gain,
                                sv.chrom_id,
                                sv.pos_bed,
                                sv.end_bed,
                                opts.sv_min_size,
                            )
                        };
                        full_rank_in.b_gain = db.benign_gain.index.any_covering(
                            sv.chrom_id,
                            sv.pos_bed,
                            sv.end_bed,
                            |iv| !db.benign_gain.coord(&iv.val).is_empty(),
                        );
                        let (all_g, some_g) = has_po_benign_flags(
                            &db.benign_gain,
                            &db.benign_gain_genes,
                            sv.chrom_id,
                            sv.pos_bed,
                            sv.end_bed,
                            &sv_gene_names,
                            opts.fix_upstream_bugs,
                        );
                        full_rank_in.po_b_gain_all_g = all_g;
                        full_rank_in.po_b_gain_some_g = some_g;
                    }

                    struct SplitRankOwned<'a> {
                        gene: &'a str,
                        hi: &'a str,
                        morbid: &'a str,
                        location: String,
                        location2: String,
                        cds_len: i64,
                        cds_pct: i64,
                        has_p_snvindel: bool,
                        nb_exons: usize,
                        frameshift: &'static str,
                        pli: &'a str,
                        hi_percent: &'a str,
                    }

                    let mut split_owned: Vec<SplitRankOwned<'_>> = Vec::with_capacity(hits.len());
                    for hit in hits {
                        let (loc, loc2, _dist_ss, _ss_type, fs, is_start, is_end) =
                            compute_gene_impact(db, sv, hit);
                        let g = hit.tx.gene_name.as_str();
                        let has_snv = if sv.sv_type_norm == "DEL" {
                            db.patho_snvindel.index.any_contained(
                                sv.chrom_id,
                                is_start,
                                is_end,
                                |_| true,
                            )
                        } else {
                            false
                        };
                        split_owned.push(SplitRankOwned {
                            gene: g,
                            hi: lookup_gene_col(db, hi_loc, g),
                            morbid: lookup_gene_col(db, morbid_loc, g),
                            location: loc,
                            location2: loc2,
                            cds_len: hit.ov_cds_len,
                            cds_pct: hit.cds_pct,
                            has_p_snvindel: has_snv,
                            nb_exons: hit.tx.exon_len as usize,
                            frameshift: fs,
                            pli: lookup_gene_col(db, pli_loc, g),
                            hi_percent: lookup_gene_col(db, ddd_hi_loc, g),
                        });
                    }
                    let split_ins: Vec<SplitRankInput<'_>> = split_owned
                        .iter()
                        .map(|s| SplitRankInput {
                            gene: s.gene,
                            hi: s.hi,
                            morbid: s.morbid,
                            location: &s.location,
                            location2: &s.location2,
                            cds_len: s.cds_len,
                            cds_pct: s.cds_pct,
                            has_p_snvindel: s.has_p_snvindel,
                            nb_exons: s.nb_exons,
                            frameshift: s.frameshift,
                            pli: s.pli,
                            hi_percent: s.hi_percent,
                        })
                        .collect();
                    rank_sv_with_opts(&full_rank_in, &split_ins, opts.fix_upstream_bugs, false)
                }
            };

            if !opts.rank_filter.allows(rank.acmg_class) {
                return None;
            }
            Some(RankedSv {
                sv_idx,
                sort_score: rank.score_opt.unwrap_or(-99.0),
                bed_order: sv.bed_order,
                rank,
            })
        })
        .collect();

    // Sort surviving SVs descending by ranking score, tie-break by BED order (matches AnnotSV-write.tcl:1515)
    ranked.par_sort_by(|a, b| {
        b.sort_score
            .partial_cmp(&a.sort_score)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(a.bed_order.cmp(&b.bed_order))
    });

    // Count identical (chrom, pos_bed, end_bed) coordinates across the BED (for exact AnnotSV 3.5.10 po_B parity)
    let mut coord_mult: FxHashMap<(usize, i64, i64), usize> = FxHashMap::default();
    if !opts.fix_upstream_bugs {
        for sv in &vcf.svs {
            *coord_mult
                .entry((sv.chrom_id, sv.pos_bed, sv.end_bed))
                .or_insert(0) += 1;
        }
    }

    if out_path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("bgz"))
    {
        anyhow::bail!(
            "BGZF output ('{}') is not supported: annotsv-rs writes multi-member gzip (.tsv.gz), not BGZF",
            out_path.display()
        );
    }

    // Prepare output file
    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let out_file = File::create(out_path)?;
    let is_gz = out_path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("gz"));
    let mut writer = BufWriter::with_capacity(8 << 20, out_file);

    let mut header = build_header(db, vcf, opts.sv_input_info);
    header.push('\n');
    if is_gz {
        writer.write_all(&compress_gzip_member(header.as_bytes())?)?;
    } else {
        writer.write_all(header.as_bytes())?;
    }

    // Pass 3 (streamed parallel batches): annotate, format, and (if .gz) compress chunks in
    // parallel, writing in deterministic sorted order with bounded O(chunk) memory.
    let est_samples = vcf.sample_names.len().max(1);
    let subchunk_svs = (512 * 64 / est_samples.max(64)).clamp(32, 512);
    let num_workers = rayon::current_num_threads().max(1);
    let batch_svs = (subchunk_svs * num_workers * 2).max(subchunk_svs);

    let mut full_rows = 0usize;
    let mut split_rows = 0usize;

    for batch in ranked.chunks(batch_svs) {
        let subchunks: Vec<&[RankedSv]> = batch.chunks(subchunk_svs).collect();
        let results: Result<Vec<(Vec<u8>, usize, usize)>> = subchunks
            .into_par_iter()
            .map(|chunk| -> Result<(Vec<u8>, usize, usize)> {
                let mut text = String::with_capacity(chunk.len() * 1024);
                let mut c_full = 0usize;
                let mut c_split = 0usize;
                for item in chunk {
                    let sv = &vcf.svs[item.sv_idx];
                    let hits = &per_sv_genes[item.sv_idx];
                    let (f, s) = format_sv_into(
                        &mut text,
                        db,
                        vcf,
                        sv,
                        hits,
                        &item.rank,
                        opts,
                        any_sv_overlaps_gene,
                        &global_overlapped_genes,
                        &coord_mult,
                    )?;
                    c_full += f;
                    c_split += s;
                }
                let bytes = if is_gz {
                    compress_gzip_member(text.as_bytes())?
                } else {
                    text.into_bytes()
                };
                Ok((bytes, c_full, c_split))
            })
            .collect();

        for (bytes, c_full, c_split) in results? {
            writer.write_all(&bytes)?;
            full_rows += c_full;
            split_rows += c_split;
        }
    }
    writer.flush()?;

    // Always clear any stale .unannotated.tsv from a prior run (AnnotSV-vcf.tcl:355)
    let unann_path = unannotated_path_for(out_path);
    if !vcf.unannotated_lines.is_empty() {
        let mut uw = BufWriter::new(File::create(unann_path)?);
        for u in &vcf.unannotated_lines {
            uw.write_all(u.as_bytes())?;
            uw.write_all(b"\n")?;
        }
        uw.flush()?;
    } else if unann_path.exists() {
        let _ = std::fs::remove_file(&unann_path);
    }

    Ok((full_rows, split_rows))
}
