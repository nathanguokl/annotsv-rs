use crate::ANNOTSV_COMPAT_VERSION;
use anyhow::{bail, Result};
use std::env;
use std::path::{Path, PathBuf};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AnnotationMode {
    Both,
    Full,
    Split,
}

impl AnnotationMode {
    pub fn parse(s: &str) -> Result<Self> {
        match s.to_ascii_lowercase().as_str() {
            "both" => Ok(Self::Both),
            "full" => Ok(Self::Full),
            "split" => Ok(Self::Split),
            other => bail!("invalid -annotationMode '{other}': expected 'both', 'full', or 'split'"),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Both => "both",
            Self::Full => "full",
            Self::Split => "split",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RankFilter {
    /// Allowed ACMG classes: indices 0..5 correspond to classes "1".."5", index 5 corresponds to "NA".
    allow: [bool; 6],
}

impl Default for RankFilter {
    fn default() -> Self {
        Self::all()
    }
}

impl RankFilter {
    pub const fn all() -> Self {
        Self { allow: [true; 6] }
    }

    /// Parse AnnotSV `-rankFiltering` specification (e.g. `"1-5,NA"`, `"3-5"`, `"1,2-4"`, `"NA"`).
    /// Matches `AnnotSV-config.tcl` lines 336-351.
    pub fn parse(raw: &str) -> Result<Self> {
        let mut allow = [false; 6];
        for tok in raw.split(',') {
            let t = tok.trim();
            if t.is_empty() {
                continue;
            }
            if t.eq_ignore_ascii_case("NA") {
                allow[5] = true;
            } else if let Some((a, b)) = t.split_once('-') {
                let Ok(start) = a.trim().parse::<u8>() else {
                    bail!("invalid -rankFiltering range '{t}': expected classes 1-5 or NA");
                };
                let Ok(end) = b.trim().parse::<u8>() else {
                    bail!("invalid -rankFiltering range '{t}': expected classes 1-5 or NA");
                };
                if !(1..=5).contains(&start) || !(1..=5).contains(&end) || start > end {
                    bail!("invalid -rankFiltering range '{t}': expected 1 <= start <= end <= 5");
                }
                for c in start..=end {
                    allow[(c - 1) as usize] = true;
                }
            } else if let Ok(c) = t.parse::<u8>() {
                if !(1..=5).contains(&c) {
                    bail!("invalid -rankFiltering class '{t}': expected 1-5 or NA");
                }
                allow[(c - 1) as usize] = true;
            } else {
                bail!("invalid -rankFiltering token '{t}': expected 1-5, range (e.g. 3-5), or NA");
            }
        }
        Ok(Self { allow })
    }

    #[inline]
    pub fn allows(self, acmg_class: &str) -> bool {
        match acmg_class {
            "1" => self.allow[0],
            "2" => self.allow[1],
            "3" => self.allow[2],
            "4" => self.allow[3],
            "5" => self.allow[4],
            "NA" => self.allow[5],
            _ => false,
        }
    }

    pub fn format_spec(self) -> String {
        let mut parts = Vec::new();
        for (i, &allowed) in self.allow.iter().enumerate().take(5) {
            if allowed {
                parts.push((i + 1).to_string());
            }
        }
        if self.allow[5] {
            parts.push("NA".to_string());
        }
        parts.join(",")
    }
}

#[derive(Clone, Debug)]
pub struct Config {
    pub input: PathBuf,
    pub output: PathBuf,
    pub annotations_dir: PathBuf,
    pub genome_build: String,
    pub tx: String,
    pub annotation_mode: AnnotationMode,
    pub sv_min_size: i64,
    pub overlap: f64,
    pub promoter_size: u32,
    pub benign_af: f64,
    pub missing_gt_in_samplesid: bool,
    pub re_select1: bool,
    pub re_select2: bool,
    pub include_ci: bool,
    pub sv_input_info: bool,
    pub rank_filter: RankFilter,
    pub bracketed_alt_max_size: u64,
    pub bracketed_alt_mode: String,
    pub svt_bed_col: Option<usize>,
    pub samplesid_bed_col: Option<usize>,
    pub threads: Option<usize>,
    /// When `false` (default), reproduces AnnotSV 3.5.10 output bit-for-bit (including upstream Tcl quirks).
    /// When `true`, fixes known upstream AnnotSV 3.5.10 Tcl bugs (`po_B_*_allG` / `someG`,
    /// duplicate-coord `po_B` multiplication, `po_P_*_hpo`, post-sort `SV_length` mismatch on multi-INS sites,
    /// ClinGen `HI`/`TS` full-row reset, `2B` loss closing parenthesis, `_`-containing `SV_type` ranking/ID
    /// truncation, intergenic-only `RE_gene` skip, and symbolic `SVLEN`-without-`END` recovery).
    pub fix_upstream_bugs: bool,
    pub overwrite: bool,
    pub quiet: bool,
}

#[allow(clippy::large_enum_variant)]
pub enum CliAction {
    Run(Config),
    PrintHelp,
    PrintVersion,
}

pub fn help_text() -> String {
    format!(
        r#"annotsv-rs {} (AnnotSV {ANNOTSV_COMPAT_VERSION} compatible — native Rust engine)
Zero Tcl, zero bedtools, multi-core, reading standard Annotations_Human directly.

USAGE:
  annotsv-rs -SVinputFile <VCF|BED> [OPTIONS]
  annotsv-rs --input <VCF|BED> --output <TSV> [OPTIONS]

Accepts both classic AnnotSV single-dash flags (-SVinputFile) and POSIX double-dash flags (--input).

CORE OPTIONS:
  -SVinputFile, --input <PATH>          Input .vcf, .vcf.gz, .vcf.bgz, .bed, .bed.gz, or .bed.bgz (required)
  -outputFile,  --output <PATH>         Output annotated TSV (.tsv or .tsv.gz; .tsv appended if omitted)
                                        [default: <input>.annotated.tsv]
  -outputDir,   --output-dir <DIR>      Directory for relative output paths
  -annotationsDir, --annotations-dir <DIR>
                                        Path containing Annotations_Human/
                                        [auto-detected from $ANNOTSV_ANNOTATIONS_DIR, $ANNOTSV, Homebrew, /usr/local/share/AnnotSV]
  -genomeBuild, --genome-build <BUILD>  GRCh38/hg38, GRCh37/hg19, or CHM13/hs1 [default: GRCh38]
  -tx,          --tx <DB>               Transcript source: RefSeq or ENSEMBL [default: RefSeq]
  -annotationMode, --annotation-mode <MODE>
                                        both, full, or split [default: both]
  -svtBEDcol,   --svt-bed-col <COL>     1-based SV type column for BED input (e.g. 4)
  -samplesidBEDcol, --samplesid-bed-col <COL>
                                        1-based Samples_ID column for BED input (e.g. 5)
  -overwrite,   --overwrite <0|1>       Overwrite existing output file [default: 1]

FILTERING & SCORING OPTIONS:
  -SVminSize,   --sv-min-size <BP>      Minimum SV length in bp [default: 50]
  -benignAF,    --benign-af <FLOAT>     Benign SV allele frequency threshold in [0, 1] [default: 0.01]
  -overlap,     --overlap <PCT>         Overlap % threshold [default: 100; only 100 is currently supported]
  -promoterSize, --promoter-size <BP>   Promoter track size in bp (auto-generated if absent) [default: 500]
  -missingGTinSamplesid, --missing-gt-in-samplesid <0|1>
                                        Include ./. and .|. in Samples_ID [default: 1]
  -REselect1,   --re-select1 <0|1>      Restrict RE_gene to morbid/HI=3/TS=3 genes [default: 1]
  -REselect2,   --re-select2 <0|1>      Exclude SV-overlapped genes from RE_gene [default: 1]
  -includeCI,   --include-ci <0|1>      Expand SV coordinates by CIPOS/CIEND [default: 1]
  -SVinputInfo, --sv-input-info <0|1>   Include VCF ID/QUAL/FILTER/INFO (and BED extra cols) [default: 1]
  -rankFiltering, --rank-filtering <SPEC>
                                        Keep only specified ACMG classes (e.g. 3-5, 1,2,NA) [default: 1-5,NA]
  -bracketedAltMaxSize, --bracketed-alt-max-size <MB>
                                        Max size (Mb) for square-bracketed SVs before BND fallback [default: 10]
  -bracketedAltMode, --bracketed-alt-mode <MODE>
                                        Allowed square-bracketed SV types (ALL or DEL,DUP,INS,INV) [default: ALL]

RUST ENGINE OPTIONS:
  -t, --threads <N>                     Worker threads (default: cgroup/scheduler CPU quota or all cores)
      --fix-upstream-bugs               Fix known upstream AnnotSV 3.5.10 Tcl bugs instead of
                                        strict bit-for-bit 3.5.10 parity [default: false]
  -q, --quiet                           Suppress progress logs
  -v, -version, --version               Print version
  -h, -help,    --help                  Print this help message
"#,
        env!("CARGO_PKG_VERSION")
    )
}

/// Normalize and validate human genome build aliases (e.g. `hg38` -> `GRCh38`, `hg19` -> `GRCh37`).
pub fn normalize_genome_build(raw: &str) -> Result<String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "grch38" | "hg38" => Ok("GRCh38".to_string()),
        "grch37" | "hg19" => Ok("GRCh37".to_string()),
        "chm13" | "t2t-chm13" | "hs1" => Ok("CHM13".to_string()),
        other => bail!(
            "unsupported -genomeBuild '{other}': annotsv-rs supports GRCh38/hg38, GRCh37/hg19, and CHM13/hs1 (mouse builds are not supported)"
        ),
    }
}

/// Ensure `-outputFile` ends with `.tsv` or `.gz`, rejecting `.bgz` because annotsv-rs writes
/// multi-member gzip (RFC 1952) rather than BGZF.
pub fn ensure_output_extension(path: PathBuf) -> Result<PathBuf> {
    let lower = path
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    if lower.ends_with(".bgz") {
        bail!(
            "BGZF output ('{}') is not supported: annotsv-rs writes multi-member gzip (.tsv.gz), not BGZF; use a .tsv or .tsv.gz output path",
            path.display()
        );
    }
    if lower.ends_with(".tsv") || lower.ends_with(".gz") {
        Ok(path)
    } else {
        let mut os = path.into_os_string();
        os.push(".tsv");
        Ok(PathBuf::from(os))
    }
}

/// Detect thread budget from HPC/container scheduler environment variables when `--threads`
/// and `RAYON_NUM_THREADS` are unset.
pub fn detect_env_threads() -> Option<usize> {
    if let Ok(v) = env::var("RAYON_NUM_THREADS") {
        if !v.trim().is_empty() {
            return None; // Let Rayon handle RAYON_NUM_THREADS natively
        }
    }
    for key in [
        "SLURM_CPUS_PER_TASK",
        "PBS_NP",
        "NSLOTS",
        "LSB_DJOB_NUMPROC",
        "OMP_NUM_THREADS",
    ] {
        if let Ok(v) = env::var(key) {
            if let Ok(n) = v.trim().parse::<usize>() {
                if n > 0 {
                    return Some(n);
                }
            }
        }
    }
    None
}

fn parse_bool_flag(name: &str, val: &str) -> Result<bool> {
    match val.to_ascii_lowercase().as_str() {
        "1" | "true" | "yes" | "on" => Ok(true),
        "0" | "false" | "no" | "off" => Ok(false),
        other => bail!("invalid boolean value '{other}' for {name}: expected 0 or 1"),
    }
}

/// Auto-discover the directory containing `Annotations_Human`.
pub fn resolve_annotations_dir(explicit: Option<PathBuf>) -> Result<PathBuf> {
    if let Some(p) = explicit {
        if p.join("Annotations_Human").is_dir() {
            return Ok(p);
        }
        // Allow user to pass .../Annotations_Human directly
        if p.file_name().and_then(|n| n.to_str()) == Some("Annotations_Human") && p.is_dir() {
            if let Some(parent) = p.parent() {
                return Ok(parent.to_path_buf());
            }
        }
        bail!(
            "annotations directory '{}' does not contain 'Annotations_Human/'",
            p.display()
        );
    }

    let mut candidates: Vec<PathBuf> = Vec::new();
    if let Ok(v) = env::var("ANNOTSV_ANNOTATIONS_DIR") {
        candidates.push(PathBuf::from(v));
    }
    if let Ok(v) = env::var("ANNOTSV") {
        let base = PathBuf::from(&v);
        candidates.push(base.join("share/AnnotSV"));
        candidates.push(base);
    }
    candidates.push(PathBuf::from("/opt/homebrew/share/AnnotSV"));
    candidates.push(PathBuf::from("/usr/local/share/AnnotSV"));
    candidates.push(PathBuf::from("/opt/annotsv/share/AnnotSV"));

    for c in &candidates {
        if c.join("Annotations_Human").is_dir() {
            return Ok(c.clone());
        }
        if c.file_name().and_then(|n| n.to_str()) == Some("Annotations_Human") && c.is_dir() {
            if let Some(parent) = c.parent() {
                return Ok(parent.to_path_buf());
            }
        }
    }

    bail!(
        "could not locate Annotations_Human directory. Pass -annotationsDir / --annotations-dir \
         or set $ANNOTSV (searched: {})",
        candidates
            .iter()
            .map(|p| p.display().to_string())
            .collect::<Vec<_>>()
            .join(", ")
    );
}

fn default_output_path(input: &Path, output_dir: Option<&Path>) -> PathBuf {
    let fname = input
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or("annotsv");
    let stem = fname
        .strip_suffix(".vcf.gz")
        .or_else(|| fname.strip_suffix(".vcf.bgz"))
        .or_else(|| fname.strip_suffix(".vcf"))
        .or_else(|| fname.strip_suffix(".bed.gz"))
        .or_else(|| fname.strip_suffix(".bed.bgz"))
        .or_else(|| fname.strip_suffix(".bed"))
        .unwrap_or(fname);
    let out_name = format!("{stem}.annotated.tsv");
    if let Some(dir) = output_dir {
        dir.join(out_name)
    } else if let Some(parent) = input.parent() {
        if parent.as_os_str().is_empty() {
            PathBuf::from(out_name)
        } else {
            parent.join(out_name)
        }
    } else {
        PathBuf::from(out_name)
    }
}

pub fn parse_args<I, S>(iter: I) -> Result<CliAction>
where
    I: IntoIterator<Item = S>,
    S: Into<String>,
{
    let args: Vec<String> = iter.into_iter().map(Into::into).collect();
    if args.len() <= 1 {
        return Ok(CliAction::PrintHelp);
    }

    let mut input: Option<PathBuf> = None;
    let mut output: Option<PathBuf> = None;
    let mut output_dir: Option<PathBuf> = None;
    let mut annotations_dir: Option<PathBuf> = None;
    let mut genome_build = "GRCh38".to_string();
    let mut tx = "RefSeq".to_string();
    let mut annotation_mode = AnnotationMode::Both;
    let mut sv_min_size: i64 = 50;
    let mut overlap: f64 = 100.0;
    let mut promoter_size: u32 = 500;
    let mut benign_af: f64 = 0.01;
    let mut missing_gt_in_samplesid = true;
    let mut re_select1 = true;
    let mut re_select2 = true;
    let mut include_ci = true;
    let mut sv_input_info = true;
    let mut rank_filter = RankFilter::all();
    let mut bracketed_alt_max_size: u64 = 10;
    let mut bracketed_alt_mode = "ALL".to_string();
    let mut svt_bed_col: Option<usize> = None;
    let mut samplesid_bed_col: Option<usize> = None;
    let mut threads: Option<usize> = None;
    let mut fix_upstream_bugs = false;
    let mut overwrite = true;
    let mut quiet = false;

    let mut i = 1;
    while i < args.len() {
        let raw = args[i].as_str();
        // Support --key=value and -key=value
        let (flag, inline_val) = match raw.split_once('=') {
            Some((k, v)) if k.starts_with('-') => (k, Some(v)),
            _ => (raw, None),
        };

        // Normalize leading dashes & lowercase for matching classic AnnotSV + POSIX flags
        let norm = flag.trim_start_matches('-').to_ascii_lowercase().replace('_', "-");

        let take_val = |idx: &mut usize, name: &str| -> Result<String> {
            if let Some(v) = inline_val {
                return Ok(v.to_string());
            }
            if *idx + 1 >= args.len() {
                bail!("missing value for option '{name}'");
            }
            *idx += 1;
            Ok(args[*idx].clone())
        };

        match norm.as_str() {
            "h" | "help" => return Ok(CliAction::PrintHelp),
            "v" | "version" => return Ok(CliAction::PrintVersion),
            "svinputfile" | "sv-input-file" | "input" | "i" => {
                input = Some(PathBuf::from(take_val(&mut i, flag)?));
            }
            "outputfile" | "output-file" | "output" | "o" => {
                output = Some(PathBuf::from(take_val(&mut i, flag)?));
            }
            "outputdir" | "output-dir" => {
                output_dir = Some(PathBuf::from(take_val(&mut i, flag)?));
            }
            "annotationsdir" | "annotations-dir" => {
                annotations_dir = Some(PathBuf::from(take_val(&mut i, flag)?));
            }
            "genomebuild" | "genome-build" => {
                genome_build = normalize_genome_build(&take_val(&mut i, flag)?)?;
            }
            "tx" => {
                let v = take_val(&mut i, flag)?;
                tx = match v.to_ascii_lowercase().as_str() {
                    "refseq" => "RefSeq".to_string(),
                    "ensembl" => "ENSEMBL".to_string(),
                    _ => bail!("invalid -tx '{v}': expected RefSeq or ENSEMBL"),
                };
            }
            "annotationmode" | "annotation-mode" | "typeofannotation" | "type-of-annotation" => {
                annotation_mode = AnnotationMode::parse(&take_val(&mut i, flag)?)?;
            }
            "svminsize" | "sv-min-size" => {
                let v = take_val(&mut i, flag)?;
                sv_min_size = v.parse().map_err(|_| anyhow::anyhow!("invalid -SVminSize '{v}'"))?;
                if sv_min_size < 0 {
                    bail!("-SVminSize must be >= 0 (got '{v}')");
                }
            }
            "overlap" => {
                let v = take_val(&mut i, flag)?;
                overlap = v.parse().map_err(|_| anyhow::anyhow!("invalid -overlap '{v}'"))?;
                if !overlap.is_finite() || !(overlap > 0.0 && overlap <= 100.0) {
                    bail!("-overlap must be in (0, 100] (got '{v}')");
                }
                if (overlap - 100.0).abs() > f64::EPSILON {
                    bail!(
                        "only -overlap 100 is currently supported in annotsv-rs (got '{v}'); fractional overlap thresholds are not yet implemented"
                    );
                }
            }
            "promotersize" | "promoter-size" => {
                let v = take_val(&mut i, flag)?;
                promoter_size = v.parse().map_err(|_| anyhow::anyhow!("invalid -promoterSize '{v}'"))?;
            }
            "benignaf" | "benign-af" => {
                let v = take_val(&mut i, flag)?;
                benign_af = v.parse().map_err(|_| anyhow::anyhow!("invalid -benignAF '{v}'"))?;
                if !benign_af.is_finite() || !(0.0..=1.0).contains(&benign_af) {
                    bail!("-benignAF must be a finite number in [0, 1] (got '{v}')");
                }
            }
            "missinggtinsamplesid" | "missing-gt-in-samplesid" => {
                let v = take_val(&mut i, flag)?;
                missing_gt_in_samplesid = parse_bool_flag(flag, &v)?;
            }
            "reselect1" | "re-select1" => {
                let v = take_val(&mut i, flag)?;
                re_select1 = parse_bool_flag(flag, &v)?;
            }
            "reselect2" | "re-select2" => {
                let v = take_val(&mut i, flag)?;
                re_select2 = parse_bool_flag(flag, &v)?;
            }
            "includeci" | "include-ci" => {
                let v = take_val(&mut i, flag)?;
                include_ci = parse_bool_flag(flag, &v)?;
            }
            "svinputinfo" | "sv-input-info" => {
                let v = take_val(&mut i, flag)?;
                sv_input_info = parse_bool_flag(flag, &v)?;
            }
            "rankfiltering" | "rank-filtering" => {
                let v = take_val(&mut i, flag)?;
                rank_filter = RankFilter::parse(&v)?;
            }
            "bracketedaltmaxsize" | "bracketed-alt-max-size" => {
                let v = take_val(&mut i, flag)?;
                bracketed_alt_max_size = v
                    .parse()
                    .map_err(|_| anyhow::anyhow!("invalid -bracketedAltMaxSize '{v}'"))?;
            }
            "bracketedaltmode" | "bracketed-alt-mode" => {
                let v = take_val(&mut i, flag)?.to_ascii_uppercase();
                let tokens: Vec<&str> = v
                    .split(',')
                    .map(str::trim)
                    .filter(|t| !t.is_empty())
                    .collect();
                if tokens.is_empty()
                    || !tokens
                        .iter()
                        .all(|t| matches!(*t, "ALL" | "DEL" | "DUP" | "INS" | "INV"))
                {
                    bail!(
                        "invalid -bracketedAltMode '{v}': expected ALL or comma-separated subset of DEL,DUP,INS,INV"
                    );
                }
                bracketed_alt_mode = tokens.join(",");
            }
            "svtbedcol" | "svt-bed-col" => {
                let v = take_val(&mut i, flag)?;
                let c: isize = v.parse().map_err(|_| anyhow::anyhow!("invalid -svtBEDcol '{v}'"))?;
                svt_bed_col = if c >= 4 { Some(c as usize) } else { None };
            }
            "samplesidbedcol" | "samplesid-bed-col" => {
                let v = take_val(&mut i, flag)?;
                let c: isize = v.parse().map_err(|_| anyhow::anyhow!("invalid -samplesidBEDcol '{v}'"))?;
                samplesid_bed_col = if c >= 4 { Some(c as usize) } else { None };
            }
            "t" | "threads" => {
                let v = take_val(&mut i, flag)?;
                let n: usize = v.parse().map_err(|_| anyhow::anyhow!("invalid --threads '{v}'"))?;
                if n == 0 {
                    bail!("--threads must be >= 1");
                }
                threads = Some(n);
            }
            "fix-upstream-bugs" | "fixupstreambugs" => {
                fix_upstream_bugs = true;
            }
            "q" | "quiet" => {
                quiet = true;
            }
            // Unsupported clinical flags: allow empty strings from wrapper templates, but fail fast when non-empty
            "hpo" => {
                let v = take_val(&mut i, flag)?;
                if !v.trim().is_empty() {
                    bail!(
                        "-hpo '{v}' (Exomiser/PhenoGenius phenotype prioritisation) is not implemented in annotsv-rs; run upstream AnnotSV or omit -hpo"
                    );
                }
            }
            "snvindelfiles" | "snv-indel-files" => {
                let v = take_val(&mut i, flag)?;
                if !v.trim().is_empty() {
                    bail!(
                        "-snvIndelFiles '{v}' (hom/htz deletion SNV filtering) is not implemented in annotsv-rs; run upstream AnnotSV or omit -snvIndelFiles"
                    );
                }
            }
            "candidatesnvindelfiles" | "candidate-snv-indel-files" => {
                let v = take_val(&mut i, flag)?;
                if !v.trim().is_empty() {
                    bail!(
                        "-candidateSnvIndelFiles '{v}' (compound-het SNV mode) is not implemented in annotsv-rs; run upstream AnnotSV or omit -candidateSnvIndelFiles"
                    );
                }
            }
            "metrics" => {
                let v = take_val(&mut i, flag)?;
                if !v.eq_ignore_ascii_case("us") {
                    bail!("only -metrics us is currently supported (got '{v}')");
                }
            }
            "vcf" => {
                let v = take_val(&mut i, flag)?;
                if parse_bool_flag(flag, &v)? {
                    bail!("-vcf 1 (variantconvert VCF output) is not implemented in annotsv-rs");
                }
            }
            "variantconvert" | "bcftools" | "bedtools" => {
                // Accepted as no-op compatibility flags so AnnotSV shell commands work unmodified
                let _ = take_val(&mut i, flag)?;
            }
            "overwrite" => {
                let v = take_val(&mut i, flag)?;
                overwrite = parse_bool_flag(flag, &v)?;
            }
            other => {
                bail!("unrecognized option '{flag}' (normalized: '{other}'). Run with --help for usage.");
            }
        }
        i += 1;
    }

    let input = input.ok_or_else(|| {
        anyhow::anyhow!("missing required option -SVinputFile / --input <VCF|BED>. Run with --help for usage.")
    })?;
    let annotations_dir = resolve_annotations_dir(annotations_dir)?;

    let output = match (output, output_dir.as_deref()) {
        (Some(out), Some(dir)) if out.is_relative() => ensure_output_extension(dir.join(out))?,
        (Some(out), _) => ensure_output_extension(out)?,
        (None, dir) => default_output_path(&input, dir),
    };

    Ok(CliAction::Run(Config {
        input,
        output,
        annotations_dir,
        genome_build,
        tx,
        annotation_mode,
        sv_min_size,
        overlap,
        promoter_size,
        benign_af,
        missing_gt_in_samplesid,
        re_select1,
        re_select2,
        include_ci,
        sv_input_info,
        rank_filter,
        bracketed_alt_max_size,
        bracketed_alt_mode,
        svt_bed_col,
        samplesid_bed_col,
        threads,
        fix_upstream_bugs,
        overwrite,
        quiet,
    }))
}
