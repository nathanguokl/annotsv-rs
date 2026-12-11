use crate::index::{chrom_to_id, ORDERED_CHROMS};
use anyhow::{bail, Context, Result};
use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::cmp::Ordering;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

#[derive(Clone, Debug)]
pub enum InputKind {
    Vcf {
        has_format: bool,
        sample_names: Vec<String>,
    },
    /// BED input columns after `SV_chrom`, `SV_start`, `SV_end`, `SV_length`
    /// (preserving the exact user column headers, `SV_type`, and `Samples_ID` order).
    Bed {
        extra_headers: Vec<String>,
        has_svt_col: bool,
    },
}

pub struct ParsedSv {
    pub chrom_id: usize,
    pub chrom_str: &'static str,
    pub pos_bed: i64, // 0-based
    pub end_bed: i64, // 0-based half-open == 1-based inclusive end
    pub orig_pos_vcf: i64,
    pub sv_type: String,
    pub sv_type_norm: &'static str,
    /// True in strict AnnotSV 3.5.10 mode when `SV_type` contains `_` (e.g. `DEL_ALU`),
    /// replicating upstream `AnnotSV-write.tcl:1486` skipping `achieveSVrankingLoss`/`Gain`.
    pub section1_rank_only: bool,
    pub svlen_str: String,
    pub samples_id: String,
    pub id_col: String,
    pub ref_col: String,
    pub alt_col: String,
    pub qual_filter_info: String,   // QUAL\tFILTER\tINFO (VCF) or unused (BED)
    pub format_and_samples: String, // FORMAT\t<samples...> (VCF) or tab-joined cols 4..end (BED)
    pub annotsv_id: String,
    pub bed_order: usize,
}

pub struct ParsedVcf {
    pub kind: InputKind,
    pub sample_names: Vec<String>,
    pub svs: Vec<ParsedSv>,
    pub unannotated_lines: Vec<String>,
}

#[derive(Clone, Debug)]
pub struct VcfParseOptions {
    pub sv_min_size: i64,
    pub missing_gt_in_samplesid: bool,
    pub include_ci: bool,
    pub sv_input_info: bool,
    pub bracketed_alt_max_size: u64,
    pub bracketed_alt_mode: String,
    pub fix_upstream_bugs: bool,
    pub svt_bed_col: Option<usize>,
    pub samplesid_bed_col: Option<usize>,
}

impl Default for VcfParseOptions {
    fn default() -> Self {
        Self {
            sv_min_size: 50,
            missing_gt_in_samplesid: true,
            include_ci: true,
            sv_input_info: true,
            bracketed_alt_max_size: 10,
            bracketed_alt_mode: "ALL".to_string(),
            fix_upstream_bugs: false,
            svt_bed_col: None,
            samplesid_bed_col: None,
        }
    }
}

/// Check if an uppercase string contains `<CNn>` with `n > 1` (matches `AnnotSV-general.tcl:269-270`).
fn has_cn_gt_1(up: &str) -> bool {
    let bytes = up.as_bytes();
    let mut i = 0;
    while i + 4 < bytes.len() {
        if &bytes[i..i + 3] == b"<CN" {
            let mut j = i + 3;
            while j < bytes.len() && bytes[j].is_ascii_digit() {
                j += 1;
            }
            if j > i + 3 && j < bytes.len() && bytes[j] == b'>' {
                if let Ok(n) = up[i + 3..j].parse::<u64>() {
                    if n > 1 {
                        return true;
                    }
                }
                i = j + 1;
                continue;
            }
        }
        i += 1;
    }
    false
}

/// Exact port of `AnnotSV-general.tcl:262-282` (`normalizeSVtype`).
pub fn normalize_sv_type(s: &str) -> &'static str {
    let up = s.to_ascii_uppercase();
    if up.contains("DEL") || up.contains("LOSS") || up.contains("<CN0>") || up.contains("<CN1>") {
        "DEL"
    } else if up.contains("DUP") || up.contains("GAIN") || up.contains("MCNV") || has_cn_gt_1(&up) {
        "DUP"
    } else if up.contains("INV") {
        "INV"
    } else if up.contains("INS")
        || up.contains("MEI")
        || up.contains("ALU")
        || up.contains("LINE")
        || up.contains("SVA")
    {
        "INS"
    } else if up.contains("TRA") || up.contains("TRN") {
        "TRA"
    } else {
        ""
    }
}

/// Exact token match (`^KEY=...` or `;KEY=...`), used when checking whether to append synthetic keys.
fn has_exact_info_key(info: &str, key: &str) -> bool {
    for part in info.split(';') {
        if let Some(rest) = part.strip_prefix(key) {
            if rest.starts_with('=') {
                return true;
            }
        }
    }
    false
}

/// Match Tcl `regexp "KEY=([^;]+)" $INFOcol` (allows caller prefixes such as `gridss_CIPOS=`).
fn extract_info_substr<'a>(info: &'a str, key_eq: &str) -> Option<&'a str> {
    let idx = info.find(key_eq)?;
    let rest = &info[idx + key_eq.len()..];
    let end = rest.find(';').unwrap_or(rest.len());
    if end == 0 {
        None
    } else {
        Some(&rest[..end])
    }
}

/// Match Tcl `regexp "SVLEN=([0-9-]+)" $INFOcol`.
fn extract_info_svlen(info: &str) -> Option<&str> {
    let idx = info.find("SVLEN=")?;
    let rest = &info[idx + 6..];
    let len = rest
        .bytes()
        .take_while(|&b| b.is_ascii_digit() || b == b'-')
        .count();
    if len == 0 {
        None
    } else {
        Some(&rest[..len])
    }
}

/// Match Tcl `regexp ";END=([0-9]+)" $INFOcol || regexp "^END=([0-9]+)" $INFOcol`.
fn extract_info_end(info: &str) -> Option<i64> {
    let rest = if let Some(r) = info.strip_prefix("END=") {
        r
    } else {
        let idx = info.find(";END=")?;
        &info[idx + 5..]
    };
    let len = rest.bytes().take_while(|b| b.is_ascii_digit()).count();
    if len == 0 {
        None
    } else {
        rest[..len].parse::<i64>().ok()
    }
}

/// Match Tcl `regsub "KEY=[^;]+" $info "KEY=$new_val" info`.
fn replace_info_substr(info: &str, key_eq: &str, new_val: &str) -> String {
    if let Some(idx) = info.find(key_eq) {
        let val_start = idx + key_eq.len();
        let rest = &info[val_start..];
        let val_len = rest.find(';').unwrap_or(rest.len());
        if val_len > 0 {
            let mut out = String::with_capacity(info.len() + new_val.len());
            out.push_str(&info[..val_start]);
            out.push_str(new_val);
            out.push_str(&info[val_start + val_len..]);
            return out;
        }
    }
    info.to_string()
}

/// Match `AnnotSV-vcf.tcl` line 558:
/// `regexp "(INS|INSERTED_SEQUENCE|INSSEQ|SEQ|CONSENSUS)=([acgtnACGTN]+)" $INFOcol`
fn extract_insseq<'a>(info: &'a str) -> Option<&'a str> {
    const KEYS: [&str; 5] = [
        "INS=",
        "INSERTED_SEQUENCE=",
        "INSSEQ=",
        "SEQ=",
        "CONSENSUS=",
    ];
    let mut best: Option<(usize, &'a str)> = None;
    for key in KEYS {
        let mut offset = 0;
        while let Some(rel) = info[offset..].find(key) {
            let abs = offset + rel;
            let val_start = abs + key.len();
            let rest = &info[val_start..];
            let seq_len = rest
                .bytes()
                .take_while(|&b| {
                    matches!(
                        b,
                        b'A' | b'C' | b'G' | b'T' | b'N' | b'a' | b'c' | b'g' | b't' | b'n'
                    )
                })
                .count();
            if seq_len > 0 {
                if best.is_none_or(|(bpos, _)| abs < bpos) {
                    best = Some((abs, &rest[..seq_len]));
                }
                break;
            }
            offset = val_start;
        }
    }
    best.map(|(_, s)| s)
}

fn is_acgtn_only(s: &str) -> bool {
    !s.is_empty()
        && s.bytes().all(|b| {
            matches!(
                b,
                b'A' | b'C' | b'G' | b'T' | b'N' | b'a' | b'c' | b'g' | b't' | b'n'
            )
        })
}

fn is_acgtn_dot_star(s: &str) -> bool {
    !s.is_empty()
        && s.bytes().all(|b| {
            matches!(
                b,
                b'A' | b'C'
                    | b'G'
                    | b'T'
                    | b'N'
                    | b'a'
                    | b'c'
                    | b'g'
                    | b't'
                    | b'n'
                    | b'.'
                    | b'*'
            )
        })
}

fn strip_chr_prefix(raw: &str) -> &str {
    if raw.len() >= 3 && raw[..3].eq_ignore_ascii_case("chr") {
        &raw[3..]
    } else {
        raw
    }
}

/// Match Tcl `regsub "chr" $s ""` (removes first exact lowercase `"chr"`).
fn strip_first_chr_exact(s: &str) -> String {
    if let Some(idx) = s.find("chr") {
        let mut out = String::with_capacity(s.len() - 3);
        out.push_str(&s[..idx]);
        out.push_str(&s[idx + 3..]);
        out
    } else {
        s.to_string()
    }
}

fn strip_prefix_ignore_ascii_case<'a>(s: &'a str, prefix: &str) -> &'a str {
    if !prefix.is_empty()
        && s.len() >= prefix.len()
        && s[..prefix.len()].eq_ignore_ascii_case(prefix)
    {
        &s[prefix.len()..]
    } else {
        s
    }
}

fn strip_suffix_ignore_ascii_case<'a>(s: &'a str, suffix: &str) -> &'a str {
    if !suffix.is_empty()
        && s.len() >= suffix.len()
        && s[s.len() - suffix.len()..].eq_ignore_ascii_case(suffix)
    {
        &s[..s.len() - suffix.len()]
    } else {
        s
    }
}

/// Parse square-bracketed breakend ALT notation (VCF Type 3: e.g. `T[12:5000[`, `]2:5000]T`, `A]2:321681]`).
fn parse_bracketed_alt(alt: &str) -> Option<(&str, u8, &str, i64, u8, &str)> {
    let bytes = alt.as_bytes();
    let first = bytes.iter().position(|&b| b == b'[' || b == b']')?;
    let second_rel = bytes[first + 1..]
        .iter()
        .position(|&b| b == b'[' || b == b']')?;
    let second = first + 1 + second_rel;
    let base_left = &alt[..first];
    let bracket_left = bytes[first];
    let inner = &alt[first + 1..second];
    let bracket_right = bytes[second];
    let base_right = &alt[second + 1..];
    if (!base_left.is_empty() && !is_acgtn_only(base_left))
        || (!base_right.is_empty() && !is_acgtn_only(base_right))
    {
        return None;
    }
    let (m_chrom, m_pos_s) = inner.rsplit_once(':')?;
    if m_chrom.is_empty() || m_pos_s.is_empty() || !m_pos_s.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let m_pos: i64 = m_pos_s.parse().ok()?;
    Some((
        base_left,
        bracket_left,
        strip_chr_prefix(m_chrom),
        m_pos,
        bracket_right,
        base_right,
    ))
}

/// Exact port of `AnnotSV-general.tcl:140-171` (`removeREFinBracketedALT`).
fn remove_ref_in_bracketed_alt(r: &str, a: &str) -> (String, String) {
    if let Some((base_left, _bl, m_chrom, m_pos, _br, base_right)) = parse_bracketed_alt(a) {
        let (bl_norm, br_norm) = if base_left.len() > 1 {
            (strip_prefix_ignore_ascii_case(base_left, r), base_right)
        } else if base_right.len() > 1 {
            (base_left, strip_suffix_ignore_ascii_case(base_right, r))
        } else {
            ("", "")
        };
        let norm_alt = format!("{bl_norm};{m_chrom}:{m_pos};{br_norm}");
        (String::new(), norm_alt)
    } else {
        (r.to_string(), a.to_string())
    }
}

fn hash_ref_alt(r: &str, a: &str) -> u64 {
    let (nr, na) = remove_ref_in_bracketed_alt(r, a);
    let mut h = 0xcbf29ce484222325u64;
    for &b in nr.as_bytes() {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h ^= 0xff;
    for &b in na.as_bytes() {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h
}

/// Sanitize `SV_type` for `AnnotSV_ID` (`AnnotSV-write.tcl:1261`).
fn sanitize_sv_type_for_id(sv_type: &str) -> String {
    sv_type.replace([' ', '.', '(', ')', ':', ';'], "_")
}

/// Replicate `AnnotSV-write.tcl:50-51` & `1486` when `SV_type` contains `_` (e.g. `DEL_ALU`):
/// returns `(final_annotsv_id, section1_rank_only)`.
fn apply_upstream_underscore_id_quirk(
    full_id: &str,
    sv_type_norm: &str,
    fix_upstream_bugs: bool,
) -> (String, bool) {
    if fix_upstream_bugs {
        return (full_id.to_string(), false);
    }
    let parts: Vec<&str> = full_id.split('_').collect();
    if parts.len() > 5 {
        let truncated = parts[..5].join("_");
        let end_minus_1 = parts[parts.len() - 2];
        let achieve_norm = normalize_sv_type(end_minus_1);
        let section1_only =
            (sv_type_norm == "DEL" || sv_type_norm == "DUP") && achieve_norm != sv_type_norm;
        (truncated, section1_only)
    } else {
        (full_id.to_string(), false)
    }
}

/// Normalize BED `Samples_ID` delimiters (`AnnotSV-general.tcl:532`):
/// replaces runs of spaces, `|`, `,`, `;`, `/` (with optional surrounding spaces) with `,`.
fn normalize_bed_samples_id(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len());
    let bytes = raw.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        if matches!(bytes[i], b' ' | b'|' | b',' | b';' | b'/') {
            // Check if this is a delimiter sequence:
            // Tcl: split $part2 " +| *\\| *| *, *| *; *| */ *"
            // Notice Tcl's `split` splits on ANY single char in the charset string!
            // Wait: in Tcl `split` treats its 2nd arg as a set of delimiter characters (not regex),
            // so each char in ` |,;/*+` splits into an element and `join ... ","` turns each into `,`.
            // Wait: let's handle the intended delimiters ` `, `|`, `,`, `;`, `/` cleanly:
            // Collapse surrounding spaces around `|`, `,`, `;`, `/` or runs of spaces into a single `,`.
            let start = i;
            while i < bytes.len() && bytes[i] == b' ' {
                i += 1;
            }
            if i < bytes.len() && matches!(bytes[i], b'|' | b',' | b';' | b'/') {
                i += 1;
                while i < bytes.len() && bytes[i] == b' ' {
                    i += 1;
                }
                out.push(',');
            } else if i > start {
                out.push(',');
            }
        } else {
            let ch = raw[i..].chars().next().unwrap();
            out.push(ch);
            i += ch.len_utf8();
        }
    }
    out
}

fn bracketed_mode_allows(mode: &str, svt: &str) -> bool {
    mode.contains("ALL") || mode.contains(svt)
}

/// Zero-allocation lexicographical comparison of two `i64` decimal representations
/// (matches `LC_ALL=C sort` on column 3 without allocating `to_string()` inside sort comparators).
#[inline]
fn cmp_i64_lexical(a: i64, b: i64) -> Ordering {
    if a == b {
        return Ordering::Equal;
    }
    #[inline]
    fn fmt_i64(n: i64, buf: &mut [u8; 24]) -> &[u8] {
        let neg = n < 0;
        let mut u = n.unsigned_abs();
        let mut i = buf.len();
        if u == 0 {
            i -= 1;
            buf[i] = b'0';
        } else {
            while u > 0 {
                i -= 1;
                buf[i] = b'0' + (u % 10) as u8;
                u /= 10;
            }
        }
        if neg {
            i -= 1;
            buf[i] = b'-';
        }
        &buf[i..]
    }
    let mut ba = [0u8; 24];
    let mut bb = [0u8; 24];
    fmt_i64(a, &mut ba).cmp(fmt_i64(b, &mut bb))
}

fn open_input_reader(path: &Path) -> Result<Box<dyn BufRead>> {
    let f = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let mut reader = BufReader::with_capacity(2 << 20, f);
    let is_gz = {
        let peek = reader.fill_buf()?;
        peek.len() >= 2 && peek[0] == 0x1f && peek[1] == 0x8b
    };
    if is_gz {
        Ok(Box::new(BufReader::with_capacity(
            2 << 20,
            MultiGzDecoder::new(reader),
        )))
    } else {
        Ok(Box::new(reader))
    }
}

fn is_bed_path(path: &Path) -> bool {
    let lower = path
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    lower.ends_with(".bed") || lower.ends_with(".bed.gz") || lower.ends_with(".bed.bgz")
}

/// Auto-detect and parse `.vcf`, `.vcf.gz`, `.bed`, or `.bed.gz` input.
pub fn parse_input(path: &Path, opts: &VcfParseOptions) -> Result<ParsedVcf> {
    if is_bed_path(path) {
        parse_bed(path, opts)
    } else {
        parse_vcf(path, opts)
    }
}

/// Parse BED / BED.GZ input matching AnnotSV-config.tcl + AnnotSV-genes.tcl + AnnotSV-write.tcl.
pub fn parse_bed(path: &Path, opts: &VcfParseOptions) -> Result<ParsedVcf> {
    let mut reader = open_input_reader(path)?;
    let mut raw_lines: Vec<String> = Vec::new();
    let mut header_line: Option<String> = None;
    let mut seen_data = false;
    let mut line = String::with_capacity(256);

    while reader.read_line(&mut line)? > 0 {
        let t = line.trim_end_matches(&['\r', '\n'][..]);
        if !t.is_empty() {
            if t.starts_with('#') {
                // AnnotSV-config.tcl:662-670: only leading `#` lines before first data line set header
                if !seen_data {
                    header_line = Some(t.trim_start_matches('#').to_string());
                }
            } else {
                seen_data = true;
                raw_lines.push(t.to_string());
            }
        }
        line.clear();
    }

    // Space-separated or malformed BED check (`AnnotSV-genes.tcl:301-305`, `test_12_SpaceSeparatedBED`).
    // Also detect an un-prefixed tab-delimited header line (e.g. `chrom\tstart\tend\tsvtype` in test_02/test_17).
    if !raw_lines.is_empty() {
        let first_parts: Vec<&str> = raw_lines[0].split('\t').collect();
        if first_parts.len() < 3 {
            bail!(
                "BED input '{}' does not appear to be tab-delimited (first data line has {} tab-separated columns; expected >= 3)",
                path.display(),
                first_parts.len()
            );
        }
        if header_line.is_none()
            && (first_parts[1].trim().parse::<i64>().is_err()
                || first_parts[2].trim().parse::<i64>().is_err())
        {
            header_line = Some(raw_lines.remove(0));
        }
    }

    let first_ncols = raw_lines
        .first()
        .map(|l| l.split('\t').count())
        .unwrap_or_else(|| {
            header_line
                .as_ref()
                .map(|h| h.split('\t').count())
                .unwrap_or(3)
        });

    // Validate -svtBEDcol and -samplesidBEDcol against first data row width
    // (AnnotSV-general.tcl:checksvtBEDcol & checksamplesidBEDcol)
    let svt_col = opts.svt_bed_col.filter(|&c| c >= 4 && c <= first_ncols);
    let sid_col = opts.samplesid_bed_col.filter(|&c| c >= 4 && c <= first_ncols);

    // Build extra headers for columns 4..end (matching AnnotSV-config.tcl:672-708 & AnnotSV-write.tcl:129-144)
    let mut append_na_samples = false;
    let mut extra_headers: Vec<String> = Vec::new();
    let effective_sid_col1: usize;

    if let Some(ref hdr) = header_line {
        let hcols: Vec<&str> = hdr.split('\t').collect();
        let mut user_k = 1usize;
        for (idx0, &raw_name) in hcols.iter().enumerate().skip(3) {
            let col1 = idx0 + 1;
            if svt_col == Some(col1) {
                extra_headers.push("SV_type".to_string());
            } else if sid_col == Some(col1) {
                extra_headers.push("Samples_ID".to_string());
            } else if raw_name.is_empty() {
                extra_headers.push(format!("user#{user_k}"));
                user_k += 1;
            } else {
                extra_headers.push(raw_name.to_string());
            }
        }
        if let Some(c) = sid_col {
            effective_sid_col1 = c;
        } else {
            extra_headers.push("Samples_ID".to_string());
            append_na_samples = true;
            effective_sid_col1 = hcols.len() + 1;
        }
    } else {
        let mut user_k = 1usize;
        for col1 in 4..=first_ncols {
            if svt_col == Some(col1) {
                extra_headers.push("SV_type".to_string());
            } else if sid_col == Some(col1) {
                extra_headers.push("Samples_ID".to_string());
            } else {
                extra_headers.push(format!("user#{user_k}"));
                user_k += 1;
            }
        }
        if let Some(c) = sid_col {
            effective_sid_col1 = c;
        } else {
            extra_headers.push("Samples_ID".to_string());
            append_na_samples = true;
            effective_sid_col1 = first_ncols + 1;
        }
    }

    let expected_total_cols = 3 + extra_headers.len();
    let mut svs: Vec<ParsedSv> = Vec::with_capacity(raw_lines.len());
    let unannotated_lines: Vec<String> = Vec::new();

    for raw in &raw_lines {
        let mut cols: Vec<String> = raw.split('\t').map(|s| s.to_string()).collect();
        if cols.len() < 3 {
            continue;
        }

        // AnnotSV-config.tcl:730: append `\tNA` when `addNAinBED` is active BEFORE column extraction
        if append_na_samples {
            cols.push("NA".to_string());
        }

        // AnnotSV-general.tcl:531-534: normalize Samples_ID delimiters & pad via lreplace if short
        let sid_idx0 = effective_sid_col1 - 1;
        if sid_idx0 < cols.len() {
            if sid_col.is_some() {
                cols[sid_idx0] = normalize_bed_samples_id(&cols[sid_idx0]);
            }
        } else {
            while cols.len() <= sid_idx0 {
                cols.push(String::new());
            }
        }

        // AnnotSV-genes.tcl:271-280: replace trailing empty field with `.`, trim whitespace on all cells
        if cols.last().is_some_and(|s| s.is_empty()) {
            if let Some(last) = cols.last_mut() {
                *last = ".".to_string();
            }
        }
        for c in &mut cols {
            let trimmed = c.trim();
            if trimmed.len() != c.len() {
                *c = trimmed.to_string();
            }
        }

        let stripped_chrom = strip_chr_prefix(&cols[0]);
        let Ok(mut pos_bed) = cols[1].parse::<i64>() else {
            continue;
        };
        let Ok(mut end_bed) = cols[2].parse::<i64>() else {
            continue;
        };
        if end_bed < pos_bed {
            std::mem::swap(&mut pos_bed, &mut end_bed);
        }
        // Note: upstream AnnotSV-genes.tcl does NOT force `end_bed = pos_bed + 1` for BED inputs!

        // AnnotSV-genes.tcl:295: non-standard contigs in BED are silently skipped (not written to .unannotated.tsv)
        let Some(chrom_id) = chrom_to_id(stripped_chrom) else {
            continue;
        };

        let sv_type = svt_col
            .and_then(|c| cols.get(c - 1))
            .cloned()
            .unwrap_or_default();
        let sv_type_norm = normalize_sv_type(&sv_type);

        // AnnotSV-write.tcl lines 1273-1280 for BED input
        let svlen_str = if sv_type_norm == "DEL" {
            (pos_bed - end_bed).to_string()
        } else if sv_type_norm == "DUP" || sv_type_norm == "INV" {
            (end_bed - pos_bed).to_string()
        } else if sv_type_norm == "TRA" {
            "0".to_string()
        } else {
            String::new()
        };

        let samples_id = cols
            .get(sid_idx0)
            .cloned()
            .unwrap_or_else(|| "NA".to_string());

        // Align extra columns strictly to header length (`theBEDlength`)
        let mut extra_vals: Vec<&str> = cols
            .iter()
            .skip(3)
            .take(expected_total_cols - 3)
            .map(|s| s.as_str())
            .collect();
        while extra_vals.len() < extra_headers.len() {
            extra_vals.push("");
        }
        let format_and_samples = extra_vals.join("\t");

        svs.push(ParsedSv {
            chrom_id,
            chrom_str: ORDERED_CHROMS[chrom_id],
            pos_bed,
            end_bed,
            orig_pos_vcf: pos_bed + 1,
            sv_type,
            sv_type_norm,
            section1_rank_only: false,
            svlen_str,
            samples_id,
            id_col: String::new(),
            ref_col: String::new(),
            alt_col: String::new(),
            qual_filter_info: String::new(),
            format_and_samples,
            annotsv_id: String::new(),
            bed_order: 0,
        });
    }

    if !raw_lines.is_empty() && svs.is_empty() {
        bail!(
            "BED input '{}' contains no valid SV records on standard chromosomes",
            path.display()
        );
    }

    // Match AnnotSV-genes.tcl: `LC_ALL=C sort -k1,1 -k2,2n`
    svs.par_sort_by(|a, b| {
        a.chrom_str
            .cmp(b.chrom_str)
            .then_with(|| a.pos_bed.cmp(&b.pos_bed))
            .then_with(|| cmp_i64_lexical(a.end_bed, b.end_bed))
            .then_with(|| a.format_and_samples.cmp(&b.format_and_samples))
    });

    // Assign AnnotSV_ID in exact BED-sorted order (`settingOfTheAnnotSVID` with ref="", alt="")
    // Duplicate identical (chrom, pos, end, sv_type) BED lines reuse `_1` (AnnotSV-general.tcl:127-134).
    let mut deb_counts: FxHashMap<String, usize> = FxHashMap::default();
    let mut id_by_key: FxHashMap<(String, u64), String> = FxHashMap::default();
    let empty_hash = hash_ref_alt("", "");
    for (idx, sv) in svs.iter_mut().enumerate() {
        sv.bed_order = idx;
        let svt_clean = sanitize_sv_type_for_id(&sv.sv_type);
        let deb = format!(
            "{}_{}_{}_{}",
            sv.chrom_str,
            sv.pos_bed + 1,
            sv.end_bed,
            svt_clean
        );
        let full_id = id_by_key
            .entry((deb.clone(), empty_hash))
            .or_insert_with(|| {
                let c = deb_counts.entry(deb.clone()).or_insert(0);
                *c += 1;
                format!("{deb}_{c}")
            })
            .clone();
        let (final_id, sec1_only) =
            apply_upstream_underscore_id_quirk(&full_id, sv.sv_type_norm, opts.fix_upstream_bugs);
        sv.annotsv_id = final_id;
        sv.section1_rank_only = sec1_only;
    }

    Ok(ParsedVcf {
        kind: InputKind::Bed {
            extra_headers,
            has_svt_col: svt_col.is_some(),
        },
        sample_names: Vec::new(),
        svs,
        unannotated_lines,
    })
}

struct RescueCandidate {
    pre_id: String,
    vcf_line: usize,
    sv: ParsedSv,
    svlen_for_g_svlen: String,
}

/// Helper matching `settingOfTheAnnotSVID` during VCF parsing (`AnnotSV-general.tcl:120-135`).
fn next_setting_id(
    deb_counts: &mut FxHashMap<String, usize>,
    id_by_key: &mut FxHashMap<(String, u64), String>,
    deb: String,
    ref_s: &str,
    alt_s: &str,
) -> String {
    let key = (deb.clone(), hash_ref_alt(ref_s, alt_s));
    id_by_key
        .entry(key)
        .or_insert_with(|| {
            let c = deb_counts.entry(deb.clone()).or_insert(0);
            *c += 1;
            format!("{deb}_{c}")
        })
        .clone()
}

/// Format `FORMAT` + sample columns strictly aligned to `sample_names.len()` so data rows
/// can NEVER have more or fewer columns than the `#CHROM` header.
fn align_format_and_samples(
    has_format: bool,
    sample_names: &[String],
    format_col: &str,
    samples_slice: &str,
) -> String {
    if !has_format {
        return String::new();
    }
    if sample_names.is_empty() {
        return format_col.to_string();
    }
    let mut out = String::with_capacity(format_col.len() + samples_slice.len() + 4);
    out.push_str(format_col);
    let mut count = 0usize;
    if !samples_slice.is_empty() {
        for s in samples_slice.split('\t') {
            if count >= sample_names.len() {
                break;
            }
            out.push('\t');
            out.push_str(s);
            count += 1;
        }
    }
    while count < sample_names.len() {
        out.push('\t');
        count += 1;
    }
    out
}

/// Parse VCF / VCF.GZ following AnnotSV-vcf.tcl (v3.5.10) semantics.
pub fn parse_vcf(path: &Path, opts: &VcfParseOptions) -> Result<ParsedVcf> {
    let mut reader = open_input_reader(path)?;

    let mut has_chrom_header = false;
    let mut has_format = false;
    let mut sample_names: Vec<String> = Vec::new();
    let mut svs: Vec<ParsedSv> = Vec::with_capacity(16_384);
    let mut unannotated_lines: Vec<String> = Vec::new();

    // Pre-sort ID & BND/TRA rescue tracking (exact AnnotSV-vcf.tcl:886-1030)
    let mut pre_deb_counts: FxHashMap<String, usize> = FxHashMap::default();
    let mut pre_id_by_key: FxHashMap<(String, u64), String> = FxHashMap::default();
    let mut g_svlen: FxHashMap<String, String> = FxHashMap::default();
    let mut squ_brack_written: FxHashSet<String> = FxHashSet::default();
    let mut rescue_order: Vec<String> = Vec::new();
    let mut rescue_map: FxHashMap<String, RescueCandidate> = FxHashMap::default();

    let max_bracketed_bp = (opts.bracketed_alt_max_size as i64).saturating_mul(1_000_000);

    let mut line = String::with_capacity(8192);
    let mut line_no = 0usize;

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        line_no += 1;
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            continue;
        }
        if trimmed.starts_with('#') {
            if trimmed.starts_with("#CHROM") {
                let cols: Vec<&str> = trimmed.split('\t').collect();
                const REQUIRED: [&str; 8] = [
                    "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                ];
                for req in REQUIRED {
                    if !cols.contains(&req) {
                        bail!(
                            "VCF header in '{}' is badly formatted: missing required column '{}'",
                            path.display(),
                            req
                        );
                    }
                }
                has_chrom_header = true;
                if cols.len() >= 9 {
                    if cols[8] == "FORMAT" {
                        has_format = true;
                        if cols.len() >= 10 {
                            sample_names = cols[9..].iter().map(|s| (*s).to_string()).collect();
                        }
                    } else if cols[8..].iter().any(|c| !c.is_empty()) {
                        bail!(
                            "VCF header in '{}' is badly formatted: missing required column 'FORMAT'",
                            path.display()
                        );
                    }
                }
            }
            continue;
        }

        if !has_chrom_header {
            bail!(
                "{}: no VCF header line (prefixed with \"#CHROM\"). Check your VCF.",
                path.display()
            );
        }

        // Fast tab scan for first 9 columns so giant ALT sequences don't allocate extra copies
        let bytes = trimmed.as_bytes();
        let mut tabs = [0usize; 9];
        let mut found = 0;
        let mut pos_scan = 0;
        while found < 9 {
            if let Some(rel) = memchr::memchr(b'\t', &bytes[pos_scan..]) {
                tabs[found] = pos_scan + rel;
                pos_scan += rel + 1;
                found += 1;
            } else {
                break;
            }
        }
        if found < 7 {
            continue;
        }

        let raw_chrom = &trimmed[..tabs[0]];
        let mut pos_vcf: i64 = trimmed[tabs[0] + 1..tabs[1]].parse().unwrap_or(0);
        let mut pos_bed = pos_vcf - 1;
        let id_col = &trimmed[tabs[1] + 1..tabs[2]];
        let raw_ref = &trimmed[tabs[2] + 1..tabs[3]];
        let raw_alt = &trimmed[tabs[3] + 1..tabs[4]];
        let qual_col = &trimmed[tabs[4] + 1..tabs[5]];
        let filter_col = &trimmed[tabs[5] + 1..tabs[6]];
        let raw_info = if found >= 8 {
            &trimmed[tabs[6] + 1..tabs[7]]
        } else {
            &trimmed[tabs[6] + 1..]
        };
        let format_col = if found >= 9 {
            &trimmed[tabs[7] + 1..tabs[8]]
        } else if found == 8 {
            &trimmed[tabs[7] + 1..]
        } else {
            ""
        };
        let samples_slice = if found >= 9 {
            &trimmed[tabs[8] + 1..]
        } else {
            ""
        };

        let stripped_chrom = strip_chr_prefix(raw_chrom);

        // AnnotSV-vcf.tcl:447-453
        let mut ref_clean = strip_first_chr_exact(raw_ref);
        let mut alt_clean = strip_first_chr_exact(raw_alt);
        let mut ref_vcf = ref_clean.clone();
        let mut alt_vcf = alt_clean.clone();
        let mut info_out = if raw_info.contains("CHR2=chr") {
            raw_info.replacen("CHR2=chr", "CHR2=", 1)
        } else {
            raw_info.to_string()
        };
        let mut info_parse = info_out.replace('"', "");

        // AnnotSV 3.5.9+: encode very large sequence-resolved DEL (>10000 bp) as <DEL>
        let large_del_converted = ref_clean.len() > 10_000
            && is_acgtn_only(&ref_clean)
            && ref_clean.len() > alt_clean.len()
            && ref_clean.starts_with(&alt_clean);

        let mut ref_out_info1 = raw_ref.to_string();
        let mut alt_out_info1 = raw_alt.to_string();

        if large_del_converted {
            let delta = ref_clean.len() - alt_clean.len();
            ref_clean = alt_clean.clone();
            alt_clean = "<DEL>".to_string();
            ref_vcf = ref_clean.clone();
            alt_vcf = alt_clean.clone();
            ref_out_info1 = ref_clean.clone();
            alt_out_info1 = alt_clean.clone();
            if !has_exact_info_key(&info_parse, "SVTYPE") {
                info_parse.push_str(";SVTYPE=DEL");
            }
            if !has_exact_info_key(&info_parse, "SVLEN") {
                info_parse.push_str(&format!(";SVLEN=-{delta}"));
            }
            if !has_exact_info_key(&info_parse, "END") {
                info_parse.push_str(&format!(";END={}", pos_bed + delta as i64));
            }
            info_out = info_parse.clone();
        }

        let mut svlen_str = extract_info_svlen(&info_parse).unwrap_or("").to_string();
        let mut end_opt: Option<i64> = extract_info_end(&info_parse);
        let mut sv_type = extract_info_substr(&info_parse, "SVTYPE=")
            .unwrap_or("")
            .to_string();
        let mut cipos = extract_info_substr(&info_parse, "CIPOS=")
            .unwrap_or("")
            .to_string();
        let mut ciend = extract_info_substr(&info_parse, "CIEND=")
            .unwrap_or("")
            .to_string();
        let chr2 = extract_info_substr(&info_parse, "CHR2=")
            .unwrap_or("")
            .to_string();
        let mut cipos95 = extract_info_substr(&info_parse, "CIPOS95=")
            .unwrap_or("")
            .to_string();
        let mut ciend95 = extract_info_substr(&info_parse, "CIEND95=")
            .unwrap_or("")
            .to_string();

        let mut bnd_rescue = false;
        let mut tra_rescue = false;
        let mut square_bracketed_sv = false;
        let mut tra_mate_chrom = String::new();
        let mut tra_mate_pos_vcf = 0i64;
        let mut tra_mate_alt_id = String::new();
        let mut tra_mate_info = String::new();

        if alt_clean.starts_with('<') {
            // Type 2: Angle-bracketed symbolic ALT (<DEL>, <DUP>, <INV>, <INS>, <TRA>, <CN*>, etc.)
            let orig_end_was_none = end_opt.is_none();
            if end_opt.is_none() && !opts.fix_upstream_bugs {
                // AnnotSV-vcf.tcl:501-504
                end_opt = Some(pos_vcf);
            }

            if alt_clean.contains("<TRA>") {
                // AnnotSV-vcf.tcl:506-530
                end_opt = Some(pos_vcf);
                sv_type = "TRA".to_string();
                svlen_str = "0".to_string();
                if !chr2.is_empty() {
                    let tra_alt = format!("<TRA>_{chr2}_{pos_vcf}");
                    alt_clean = tra_alt.clone();
                    alt_out_info1 = tra_alt;
                }
            } else {
                // Normalize symbolic ALT preserving angle brackets so single-allelic `<CN0>`..`<CNn>`
                // as well as `<DEL>`, `<DUP>`, `<INV>`, `<INS>`, `<MEI>`, and multi-allelic `<CN2>,<CN3>` match.
                let svtype_alt = if alt_clean.starts_with('<') && alt_clean.ends_with('>') {
                    normalize_sv_type(&alt_clean)
                } else {
                    ""
                };
                if !svtype_alt.is_empty() {
                    sv_type = svtype_alt.to_string();
                } else {
                    sv_type = normalize_sv_type(&sv_type).to_string();
                }

                // AnnotSV-vcf.tcl:557-565: disambiguate symbolic <INS> by sequence or SVLEN
                if sv_type == "INS" {
                    if let Some(seq) = extract_insseq(&info_parse) {
                        alt_clean.push('_');
                        alt_clean.push_str(seq);
                        alt_out_info1 = alt_clean.clone();
                    } else if !svlen_str.is_empty() {
                        alt_clean.push('_');
                        alt_clean.push_str(&svlen_str);
                        alt_out_info1 = alt_clean.clone();
                    }
                }
            }

            if orig_end_was_none && opts.fix_upstream_bugs {
                if sv_type == "INS" || sv_type == "TRA" {
                    end_opt = Some(pos_vcf);
                } else if let Ok(len_v) = svlen_str.parse::<i64>() {
                    if sv_type == "DEL" || sv_type == "DUP" || sv_type == "INV" {
                        end_opt = Some(pos_vcf + len_v.abs());
                    } else {
                        end_opt = Some(pos_vcf);
                    }
                } else {
                    end_opt = Some(pos_vcf);
                }
            }

            if svlen_str.is_empty() {
                if let Some(e) = end_opt {
                    if sv_type == "DEL" {
                        svlen_str = (pos_vcf - e).to_string();
                    } else if sv_type == "DUP" || sv_type == "INV" {
                        svlen_str = (e - pos_vcf).to_string();
                    }
                }
            }
            if let Ok(len_v) = svlen_str.parse::<i64>() {
                if (sv_type == "DEL" || sv_type == "DUP" || sv_type == "INS")
                    && len_v.abs() < opts.sv_min_size
                {
                    unannotated_lines.push(format!(
                        "{stripped_chrom}_{pos_vcf}_{}_{sv_type}_{ref_clean}_{alt_vcf}: variantLength ({}) < SVminSize ({}) (line {line_no})",
                        end_opt.unwrap_or(pos_vcf),
                        len_v.abs(),
                        opts.sv_min_size
                    ));
                    continue;
                }
            }
        } else if let Some((bl_s, bl_ch, m_chrom, m_pos, br_ch, br_s)) =
            parse_bracketed_alt(&alt_clean)
        {
            // Type 3: Square-bracketed breakend notation (AnnotSV-vcf.tcl:593-806)
            square_bracketed_sv = true;
            let mut base_left = bl_s.to_string();
            let mut bracket_left = bl_ch;
            let mate_chrom = m_chrom.to_string();
            let mut mate_pos = m_pos;
            let mut bracket_right = br_ch;
            let mut base_right = br_s.to_string();

            if stripped_chrom != mate_chrom {
                // Inter-chromosomal TRA (AnnotSV-vcf.tcl:611-639)
                ref_clean = "N".to_string();
                end_opt = Some(pos_vcf);
                sv_type = "TRA".to_string();
                svlen_str = "0".to_string();

                tra_rescue = true;
                tra_mate_chrom = mate_chrom;
                tra_mate_pos_vcf = mate_pos;
                tra_mate_info = format!("{info_parse};BNDrescue");
                tra_mate_alt_id = format!("N]{stripped_chrom}:{pos_vcf}]");
            } else {
                // Intra-chromosomal BND (AnnotSV-vcf.tcl:644-805)
                if pos_vcf > mate_pos {
                    // Rescued reciprocal breakend (AnnotSV-vcf.tcl:644-706)
                    bnd_rescue = true;
                    std::mem::swap(&mut pos_vcf, &mut mate_pos);
                    pos_bed = pos_vcf - 1;

                    std::mem::swap(&mut cipos, &mut ciend);
                    info_parse = replace_info_substr(&info_parse, "CIPOS=", &cipos);
                    info_parse = replace_info_substr(&info_parse, "CIEND=", &ciend);
                    std::mem::swap(&mut cipos95, &mut ciend95);
                    info_parse = replace_info_substr(&info_parse, "CIPOS95=", &cipos95);
                    info_parse = replace_info_substr(&info_parse, "CIEND95=", &ciend95);
                    info_parse.push_str(";BNDrescue");
                    info_out = info_parse.clone();

                    if base_left.len() > 1 {
                        let s = strip_prefix_ignore_ascii_case(&base_left, &ref_clean);
                        base_left = format!("{s}N");
                    } else if base_right.len() > 1 {
                        let s = strip_suffix_ignore_ascii_case(&base_right, &ref_clean);
                        base_right = format!("N{s}");
                    } else if base_left.len() == 1 {
                        base_left = "N".to_string();
                    } else if base_right.len() == 1 {
                        base_right = "N".to_string();
                    }

                    ref_clean = "N".to_string();
                    std::mem::swap(&mut base_left, &mut base_right);
                    if bracket_left == b'[' {
                        bracket_left = b']';
                        bracket_right = b']';
                    } else {
                        bracket_left = b'[';
                        bracket_right = b'[';
                    }
                    alt_clean = format!(
                        "{base_left}{}{mate_chrom}:{mate_pos}{}{base_right}",
                        bracket_left as char, bracket_right as char
                    );
                }

                // Classify in exact upstream order: INS -> DUP -> INV -> DEL
                if (base_left.len() > 1 || base_right.len() > 1) && mate_pos == pos_vcf + 1 {
                    // Square-bracketed INS (AnnotSV-vcf.tcl:714-745)
                    let inserted_seq = if base_left.len() > 1 {
                        strip_prefix_ignore_ascii_case(&base_left, &ref_clean)
                    } else {
                        strip_suffix_ignore_ascii_case(&base_right, &ref_clean)
                    };
                    let mut len_v = inserted_seq.len() as i64;
                    sv_type = "INS".to_string();
                    end_opt = Some(pos_vcf);
                    if len_v < opts.sv_min_size {
                        unannotated_lines.push(format!(
                            "{stripped_chrom}_{pos_vcf}_{pos_vcf}_INS_{ref_clean}_{alt_vcf}: variantLength ({len_v}) < SVminSize ({}) (line {line_no})",
                            opts.sv_min_size
                        ));
                        continue;
                    }
                    if !bracketed_mode_allows(&opts.bracketed_alt_mode, "INS")
                        || len_v > max_bracketed_bp
                    {
                        len_v = 0;
                        sv_type = "BND".to_string();
                        end_opt = Some(pos_vcf);
                    }
                    svlen_str = len_v.to_string();
                    if !bnd_rescue {
                        alt_out_info1 = alt_clean.clone();
                    }
                } else if bracket_right == b']' && !base_right.is_empty() {
                    // Square-bracketed DUP (AnnotSV-vcf.tcl:746-764)
                    let mut len_v = mate_pos - pos_vcf;
                    sv_type = "DUP".to_string();
                    end_opt = Some(mate_pos);
                    if len_v < opts.sv_min_size {
                        unannotated_lines.push(format!(
                            "{stripped_chrom}_{pos_vcf}_{mate_pos}_DUP_{ref_clean}_{alt_vcf}: variantLength ({len_v}) < SVminSize ({}) (line {line_no})",
                            opts.sv_min_size
                        ));
                        continue;
                    }
                    if !bracketed_mode_allows(&opts.bracketed_alt_mode, "DUP")
                        || len_v > max_bracketed_bp
                    {
                        len_v = 0;
                        sv_type = "BND".to_string();
                        end_opt = Some(pos_vcf);
                    }
                    svlen_str = len_v.to_string();
                } else if (bracket_right == b']' && !base_left.is_empty())
                    || (bracket_right == b'[' && !base_right.is_empty())
                {
                    // Square-bracketed INV (AnnotSV-vcf.tcl:765-785) — NOT filtered by SVminSize!
                    let mut len_v = mate_pos - pos_vcf;
                    sv_type = "INV".to_string();
                    end_opt = Some(mate_pos);
                    if !bracketed_mode_allows(&opts.bracketed_alt_mode, "INV")
                        || len_v > max_bracketed_bp
                    {
                        len_v = 0;
                        sv_type = "BND".to_string();
                        end_opt = Some(pos_vcf);
                    }
                    svlen_str = len_v.to_string();
                } else if bracket_right == b'[' && !base_left.is_empty() {
                    // Square-bracketed DEL (AnnotSV-vcf.tcl:786-805)
                    let mut len_v = pos_vcf - mate_pos; // negative
                    sv_type = "DEL".to_string();
                    end_opt = Some(mate_pos);
                    if len_v.abs() < opts.sv_min_size {
                        unannotated_lines.push(format!(
                            "{stripped_chrom}_{pos_vcf}_{mate_pos}_DEL_{ref_clean}_{alt_vcf}: variantLength ({}) < SVminSize ({}) (line {line_no})",
                            len_v.abs(),
                            opts.sv_min_size
                        ));
                        continue;
                    }
                    // Upstream v3.5.10 checks `$svlen > max` on negative DEL svlen (never triggers);
                    // `--fix-upstream-bugs` checks `len_v.abs() > max_bracketed_bp`.
                    if !bracketed_mode_allows(&opts.bracketed_alt_mode, "DEL")
                        || (opts.fix_upstream_bugs && len_v.abs() > max_bracketed_bp)
                    {
                        len_v = 0;
                        sv_type = "BND".to_string();
                        end_opt = Some(pos_vcf);
                    }
                    svlen_str = len_v.to_string();
                } else {
                    sv_type = "BND".to_string();
                    svlen_str = "0".to_string();
                    end_opt = Some(pos_vcf);
                }
            }
        } else if is_acgtn_dot_star(&ref_clean) && is_acgtn_dot_star(&alt_clean) {
            // Type 1: Sequence-resolved REF/ALT (AnnotSV-vcf.tcl:809-847)
            let refbis: String = ref_clean
                .chars()
                .filter(|&c| c != '.' && c != '*')
                .collect();
            let altbis: String = alt_clean
                .chars()
                .filter(|&c| c != '.' && c != '*')
                .collect();
            let vlen = altbis.len() as i64 - refbis.len() as i64;
            if vlen.abs() < opts.sv_min_size {
                unannotated_lines.push(format!(
                    "{stripped_chrom}_{pos_vcf}_{}_{sv_type}_{ref_clean}_{alt_vcf}: variantLength ({}) < SVminSize ({}) (line {line_no})",
                    end_opt.map(|e| e.to_string()).unwrap_or_default(),
                    vlen.abs(),
                    opts.sv_min_size
                ));
                continue;
            }
            if vlen > 0 {
                if end_opt.is_none() {
                    end_opt = Some(pos_vcf);
                }
                if sv_type.is_empty() {
                    sv_type = "INS".to_string();
                }
            } else {
                if end_opt.is_none() {
                    end_opt = Some(pos_bed - vlen);
                }
                if sv_type.is_empty() {
                    sv_type = "DEL".to_string();
                }
            }
            if svlen_str.is_empty() {
                // AnnotSV-vcf.tcl:831-847: GRIDSS single breakends (`.`), complex SVs, and >=10kb alleles -> ""
                if ref_clean.contains('.') || alt_clean.contains('.') {
                    // leave svlen_str empty
                } else if refbis.len() < 10_000 && altbis.len() < 10_000 {
                    let r_up = refbis.to_ascii_uppercase();
                    let a_up = altbis.to_ascii_uppercase();
                    if a_up.contains(&r_up) || r_up.contains(&a_up) {
                        svlen_str = vlen.to_string();
                    }
                }
            }
        } else {
            unannotated_lines.push(format!(
                "{stripped_chrom}_{pos_vcf}_{}_{sv_type}_{ref_clean}_{alt_vcf}: not a known SV format (line {line_no})",
                end_opt.map(|e| e.to_string()).unwrap_or_default()
            ));
            continue;
        }

        let mut end_bed = match end_opt {
            Some(e) => e,
            None => {
                unannotated_lines.push(format!(
                    "{stripped_chrom}_{pos_vcf}__{sv_type}_{ref_clean}_{alt_vcf}: END of the SV not defined (line {line_no})"
                ));
                continue;
            }
        };

        if end_bed < pos_bed {
            std::mem::swap(&mut pos_bed, &mut end_bed);
        }
        if end_bed == pos_bed {
            end_bed = pos_bed + 1;
        }

        // Confidence interval expansion (-includeCI 1, AnnotSV-vcf.tcl:858-872)
        if opts.include_ci {
            if !cipos.is_empty() {
                if let Some(left_s) = cipos.split(',').next() {
                    if let Ok(cl) = left_s.parse::<i64>() {
                        if cl < 0 {
                            pos_bed = (pos_bed + cl).max(1);
                        }
                    }
                }
            }
            if !ciend.is_empty() {
                if let Some(right_s) = ciend.split(',').next_back() {
                    if let Ok(cr) = right_s.parse::<i64>() {
                        if cr > 0 {
                            end_bed += cr;
                        }
                    }
                }
            }
        }

        // Standard chromosome check (1..22, X, Y, M, MT)
        let Some(chrom_id) = chrom_to_id(stripped_chrom) else {
            unannotated_lines.push(format!(
                "{stripped_chrom}_{pos_vcf}_{end_bed}_{sv_type}_{ref_clean}_{alt_vcf}: chromosome \"{stripped_chrom}\" unknown (line {line_no})"
            ));
            continue;
        };

        // Pre-sort AnnotSV_ID check for BNDrescue (AnnotSV-vcf.tcl:886-893)
        if bnd_rescue {
            let deb = format!("{stripped_chrom}_{pos_vcf}_{end_bed}_{sv_type}");
            let id = next_setting_id(
                &mut pre_deb_counts,
                &mut pre_id_by_key,
                deb,
                &ref_clean,
                &alt_clean,
            );
            if squ_brack_written.contains(&id) {
                unannotated_lines.push(format!("{id}: reciprocal breakend (line {line_no})"));
                continue;
            }
        }

        // Check if TRArescue mate was already written under SVinputInfo=0 (AnnotSV-vcf.tcl:895-903)
        if square_bracketed_sv && sv_type == "TRA" {
            let id_tra_rescue =
                format!("{tra_mate_chrom}_{tra_mate_pos_vcf}_{tra_mate_pos_vcf}_TRA_{ref_clean}_<TRA>");
            if squ_brack_written.contains(&id_tra_rescue) {
                tra_rescue = false;
            }
        }

        // Samples_ID (exact AnnotSV-vcf.tcl:907-932 semantics)
        let mut samples_id = String::new();
        if !sample_names.is_empty() {
            let gt_idx = format_col.split(':').position(|k| k == "GT");
            match gt_idx {
                None => {
                    samples_id = sample_names.join(",");
                }
                Some(gi) => {
                    let mut first = true;
                    if !samples_slice.is_empty() {
                        for (si, s_val) in samples_slice.split('\t').enumerate() {
                            if si >= sample_names.len() {
                                break;
                            }
                            let gt = if gi == 0 && !s_val.contains(':') {
                                s_val
                            } else {
                                s_val.split(':').nth(gi).unwrap_or("")
                            };
                            let is_ref = if opts.fix_upstream_bugs {
                                gt == "0/0" || gt == "0|0" || gt == "0"
                            } else {
                                gt == "0/0" || gt == "0|0"
                            };
                            if !is_ref {
                                let is_missing = if opts.fix_upstream_bugs {
                                    gt == "./." || gt == ".|." || gt == "."
                                } else {
                                    gt == "./." || gt == ".|."
                                };
                                if !is_missing || opts.missing_gt_in_samplesid {
                                    if !first {
                                        samples_id.push(',');
                                    }
                                    samples_id.push_str(&sample_names[si]);
                                    first = false;
                                }
                            }
                        }
                    }
                }
            }
        }

        let qual_filter_info = format!("{qual_col}\t{filter_col}\t{info_out}");
        let format_and_samples =
            align_format_and_samples(has_format, &sample_names, format_col, samples_slice);
        let sv_type_norm = normalize_sv_type(&sv_type);

        // Compute pre-sort AnnotSV_ID (AnnotSV-vcf.tcl:941-942, 968-969)
        let deb = format!("{stripped_chrom}_{pos_vcf}_{end_bed}_{sv_type}");
        let pre_id = next_setting_id(
            &mut pre_deb_counts,
            &mut pre_id_by_key,
            deb,
            &ref_clean,
            &alt_clean,
        );

        let (emit_ref, emit_alt) = if bnd_rescue || !opts.sv_input_info {
            (ref_vcf.clone(), alt_vcf.clone())
        } else {
            (ref_out_info1, alt_out_info1)
        };

        let parsed_sv = ParsedSv {
            chrom_id,
            chrom_str: ORDERED_CHROMS[chrom_id],
            pos_bed,
            end_bed,
            orig_pos_vcf: pos_vcf,
            sv_type: sv_type.clone(),
            sv_type_norm,
            section1_rank_only: false,
            svlen_str: svlen_str.clone(),
            samples_id: samples_id.clone(),
            id_col: id_col.to_string(),
            ref_col: emit_ref,
            alt_col: emit_alt,
            qual_filter_info,
            format_and_samples: format_and_samples.clone(),
            annotsv_id: String::new(),
            bed_order: 0,
        };

        if bnd_rescue {
            if !rescue_map.contains_key(&pre_id) {
                rescue_order.push(pre_id.clone());
            }
            rescue_map.insert(
                pre_id.clone(),
                RescueCandidate {
                    pre_id: pre_id.clone(),
                    vcf_line: line_no,
                    sv: parsed_sv,
                    svlen_for_g_svlen: svlen_str.clone(),
                },
            );
        } else {
            if !opts.fix_upstream_bugs && !svlen_str.is_empty() {
                g_svlen.insert(pre_id.clone(), svlen_str.clone());
            }
            if square_bracketed_sv {
                if !opts.sv_input_info && sv_type == "TRA" {
                    squ_brack_written.insert(format!(
                        "{stripped_chrom}_{pos_vcf}_{end_bed}_TRA_{ref_clean}_<TRA>"
                    ));
                } else {
                    squ_brack_written.insert(pre_id.clone());
                }
            }
            svs.push(parsed_sv);
        }

        // Queue TRArescue partner breakend (AnnotSV-vcf.tcl:960-965, 984-989)
        if tra_rescue {
            if let Some(mate_cid) = chrom_to_id(&tra_mate_chrom) {
                let deb2 = format!("{tra_mate_chrom}_{tra_mate_pos_vcf}_{tra_mate_pos_vcf}_TRA");
                let pre_id2 = next_setting_id(
                    &mut pre_deb_counts,
                    &mut pre_id_by_key,
                    deb2,
                    "N",
                    &tra_mate_alt_id,
                );
                let mate_sv = ParsedSv {
                    chrom_id: mate_cid,
                    chrom_str: ORDERED_CHROMS[mate_cid],
                    pos_bed: tra_mate_pos_vcf - 1,
                    end_bed: tra_mate_pos_vcf,
                    orig_pos_vcf: tra_mate_pos_vcf,
                    sv_type: "TRA".to_string(),
                    sv_type_norm: "TRA",
                    section1_rank_only: false,
                    svlen_str: "0".to_string(),
                    samples_id,
                    id_col: id_col.to_string(),
                    ref_col: ref_vcf,
                    alt_col: alt_vcf,
                    qual_filter_info: format!("{qual_col}\t{filter_col}\t{tra_mate_info}"),
                    format_and_samples,
                    annotsv_id: String::new(),
                    bed_order: 0,
                };
                if !rescue_map.contains_key(&pre_id2) {
                    rescue_order.push(pre_id2.clone());
                }
                rescue_map.insert(
                    pre_id2.clone(),
                    RescueCandidate {
                        pre_id: pre_id2,
                        vcf_line: line_no,
                        sv: mate_sv,
                        svlen_for_g_svlen: "0".to_string(),
                    },
                );
            }
        }
    }

    // Resolve BND / TRA rescue candidates (AnnotSV-vcf.tcl:1020-1030)
    for pre_id in rescue_order {
        if let Some(cand) = rescue_map.remove(&pre_id) {
            if squ_brack_written.contains(&cand.pre_id) {
                unannotated_lines.push(format!(
                    "{}: reciprocal breakend (line {})",
                    cand.pre_id, cand.vcf_line
                ));
            } else {
                if !opts.fix_upstream_bugs && !cand.svlen_for_g_svlen.is_empty() {
                    g_svlen.insert(cand.pre_id, cand.svlen_for_g_svlen);
                }
                svs.push(cand.sv);
            }
        }
    }

    // Match AnnotSV-genes.tcl: `LC_ALL=C sort -k1,1 -k2,2n`
    let sv_info = opts.sv_input_info;
    svs.par_sort_by(|a, b| {
        let ord = a
            .chrom_str
            .cmp(b.chrom_str)
            .then_with(|| a.pos_bed.cmp(&b.pos_bed))
            .then_with(|| cmp_i64_lexical(a.end_bed, b.end_bed))
            .then_with(|| a.sv_type.cmp(&b.sv_type))
            .then_with(|| a.samples_id.cmp(&b.samples_id));
        if sv_info {
            ord.then_with(|| a.id_col.cmp(&b.id_col))
                .then_with(|| a.ref_col.cmp(&b.ref_col))
                .then_with(|| a.alt_col.cmp(&b.alt_col))
                .then_with(|| a.qual_filter_info.cmp(&b.qual_filter_info))
                .then_with(|| a.format_and_samples.cmp(&b.format_and_samples))
        } else {
            ord.then_with(|| a.ref_col.cmp(&b.ref_col))
                .then_with(|| a.alt_col.cmp(&b.alt_col))
                .then_with(|| a.format_and_samples.cmp(&b.format_and_samples))
        }
    });

    // Assign AnnotSV_ID in exact BED-sorted order (`AnnotSV-write.tcl:1256-1292`)
    let mut deb_counts: FxHashMap<String, usize> = FxHashMap::default();
    let mut id_by_key: FxHashMap<(String, u64), String> = FxHashMap::default();
    for (idx, sv) in svs.iter_mut().enumerate() {
        sv.bed_order = idx;
        let svt_clean = sanitize_sv_type_for_id(&sv.sv_type);
        let deb = format!(
            "{}_{}_{}_{}",
            sv.chrom_str,
            sv.pos_bed + 1,
            sv.end_bed,
            svt_clean
        );
        let ref_for_id = strip_first_chr_exact(&sv.ref_col);
        let alt_for_id = strip_first_chr_exact(&sv.alt_col);
        let full_id = next_setting_id(
            &mut deb_counts,
            &mut id_by_key,
            deb,
            &ref_for_id,
            &alt_for_id,
        );

        if !opts.fix_upstream_bugs {
            if let Some(len) = g_svlen.get(&full_id) {
                sv.svlen_str = len.clone();
            } else if sv.sv_type_norm == "DEL" {
                // Matches AnnotSV-write.tcl:1283-1290 fallback when g_SVLEN misses (e.g. CIPOS shift)
                sv.svlen_str = (sv.pos_bed - sv.end_bed).to_string();
            } else if sv.sv_type_norm == "DUP" || sv.sv_type_norm == "INV" {
                sv.svlen_str = (sv.end_bed - sv.pos_bed).to_string();
            } else if sv.sv_type_norm == "TRA" {
                sv.svlen_str = "0".to_string();
            } else {
                // Matches AnnotSV-write.tcl:1290 `else { set SVlength "" }`
                sv.svlen_str.clear();
            }
        }

        let (final_id, sec1_only) =
            apply_upstream_underscore_id_quirk(&full_id, sv.sv_type_norm, opts.fix_upstream_bugs);
        sv.annotsv_id = final_id;
        sv.section1_rank_only = sec1_only;
    }

    Ok(ParsedVcf {
        kind: InputKind::Vcf {
            has_format,
            sample_names: sample_names.clone(),
        },
        sample_names,
        svs,
        unannotated_lines,
    })
}
