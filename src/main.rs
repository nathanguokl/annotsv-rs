use annotsv_rs::annotate::{annotate_all, AnnotateOptions};
use annotsv_rs::cli::{detect_env_threads, help_text, parse_args, CliAction};
use annotsv_rs::db::{AnnotSvDb, ChromMask, DbLoadOptions};
use annotsv_rs::index::ORDERED_CHROMS;
use annotsv_rs::vcf::{parse_input, VcfParseOptions};
use annotsv_rs::ANNOTSV_COMPAT_VERSION;
use anyhow::{bail, Result};
use std::env;
use std::fs;
use std::time::Instant;

fn main() -> Result<()> {
    let raw_args: Vec<String> = env::args().collect();
    let cfg = match parse_args(raw_args.iter().cloned())? {
        CliAction::PrintHelp => {
            print!("{}", help_text());
            return Ok(());
        }
        CliAction::PrintVersion => {
            println!(
                "annotsv-rs {} (AnnotSV {ANNOTSV_COMPAT_VERSION} compatible)",
                env!("CARGO_PKG_VERSION")
            );
            return Ok(());
        }
        CliAction::Run(c) => c,
    };

    if !cfg.overwrite && cfg.output.exists() {
        bail!(
            "output file '{}' already exists and -overwrite 0 was specified",
            cfg.output.display()
        );
    }

    if let Some(n) = cfg.threads.or_else(detect_env_threads) {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()
            .ok();
    }

    let t_total = Instant::now();
    if !cfg.quiet {
        // AnnotSV-compatible provenance header
        println!("AnnotSV {ANNOTSV_COMPAT_VERSION} (annotsv-rs {})", env!("CARGO_PKG_VERSION"));
        println!("Command: {}", raw_args.join(" "));
        println!(
            "Annotations: {}/Annotations_Human/Genes/{}",
            cfg.annotations_dir.display(),
            cfg.genome_build
        );
        println!(
            "Parameters: genomeBuild={} tx={} annotationMode={} SVminSize={} overlap={} promoterSize={} benignAF={} REselect1={} REselect2={} rankFiltering={} fixUpstreamBugs={}",
            cfg.genome_build,
            cfg.tx,
            cfg.annotation_mode.as_str(),
            cfg.sv_min_size,
            cfg.overlap,
            cfg.promoter_size,
            cfg.benign_af,
            u8::from(cfg.re_select1),
            u8::from(cfg.re_select2),
            cfg.rank_filter.format_spec(),
            cfg.fix_upstream_bugs,
        );
    }

    let t_load = Instant::now();
    let vcf_opts = VcfParseOptions {
        sv_min_size: cfg.sv_min_size,
        missing_gt_in_samplesid: cfg.missing_gt_in_samplesid,
        include_ci: cfg.include_ci,
        sv_input_info: cfg.sv_input_info,
        bracketed_alt_max_size: cfg.bracketed_alt_max_size,
        bracketed_alt_mode: cfg.bracketed_alt_mode.clone(),
        fix_upstream_bugs: cfg.fix_upstream_bugs,
        svt_bed_col: cfg.svt_bed_col,
        samplesid_bed_col: cfg.samplesid_bed_col,
    };

    // For typical per-sample and per-chromosome inputs (<= 32 MiB on disk), parse input first so
    // DB loading only indexes chromosomes actually present in the VCF/BED (large RAM & I/O win for
    // Nextflow scatter-gather). For very large cohort files (> 32 MiB), overlap parse + DB load.
    let input_bytes = fs::metadata(&cfg.input).map(|m| m.len()).unwrap_or(0);
    let (db, vcf) = if input_bytes <= 32 * 1024 * 1024 {
        let vcf = parse_input(&cfg.input, &vcf_opts)?;
        let mut mask: ChromMask = [false; ORDERED_CHROMS.len()];
        for sv in &vcf.svs {
            mask[sv.chrom_id] = true;
        }
        let db = AnnotSvDb::load_with_options(
            &cfg.annotations_dir,
            &cfg.genome_build,
            &cfg.tx,
            cfg.promoter_size,
            cfg.benign_af,
            DbLoadOptions {
                chrom_mask: Some(mask),
                load_benign_genes: cfg.fix_upstream_bugs,
            },
        )?;
        (db, vcf)
    } else {
        let (db_res, vcf_res) = rayon::join(
            || {
                AnnotSvDb::load_with_options(
                    &cfg.annotations_dir,
                    &cfg.genome_build,
                    &cfg.tx,
                    cfg.promoter_size,
                    cfg.benign_af,
                    DbLoadOptions {
                        chrom_mask: None,
                        load_benign_genes: cfg.fix_upstream_bugs,
                    },
                )
            },
            || parse_input(&cfg.input, &vcf_opts),
        );
        (db_res?, vcf_res?)
    };
    let load_secs = t_load.elapsed().as_secs_f64();

    let t_ann = Instant::now();
    let ann_opts = AnnotateOptions {
        sv_min_size: cfg.sv_min_size,
        annotation_mode: cfg.annotation_mode,
        re_select1: cfg.re_select1,
        re_select2: cfg.re_select2,
        sv_input_info: cfg.sv_input_info,
        rank_filter: cfg.rank_filter,
        fix_upstream_bugs: cfg.fix_upstream_bugs,
    };
    let (full_rows, split_rows) = annotate_all(&db, &vcf, ann_opts, &cfg.output)?;
    let ann_secs = t_ann.elapsed().as_secs_f64();
    let total_secs = t_total.elapsed().as_secs_f64();

    if !cfg.quiet {
        println!(
            "Done in {total_secs:.2}s (load+parse={load_secs:.2}s, annotate+rank+write={ann_secs:.2}s) | full={full_rows}, split={split_rows}, unannotated={} | output={}",
            vcf.unannotated_lines.len(),
            cfg.output.display()
        );
    }
    Ok(())
}
