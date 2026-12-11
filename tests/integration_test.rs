use annotsv_rs::annotate::{annotate_all, AnnotateOptions};
use annotsv_rs::cli::{parse_args, AnnotationMode, CliAction, RankFilter};
use annotsv_rs::db::AnnotSvDb;
use annotsv_rs::ranking::{rank_sv, rank_sv_with_opts, FullRankInput, SplitRankInput};
use annotsv_rs::vcf::{normalize_sv_type, parse_bed, parse_input, parse_vcf, VcfParseOptions};
use std::fs;
use std::path::PathBuf;

fn temp_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "annotsv_rs_test_{name}_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn cli_accepts_classic_annotsv_flags() {
    let tmp = temp_dir("cli_classic");
    fs::create_dir_all(tmp.join("Annotations_Human")).unwrap();
    let act = parse_args([
        "AnnotSV",
        "-SVinputFile",
        "in.vcf.gz",
        "-outputFile",
        "chr1.annotsv.tsv",
        "-outputDir",
        tmp.to_str().unwrap(),
        "-annotationMode",
        "both",
        "-genomeBuild",
        "GRCh38",
        "-overlap",
        "100",
        "-promoterSize",
        "500",
        "-annotationsDir",
        tmp.to_str().unwrap(),
    ])
    .unwrap();

    match act {
        CliAction::Run(cfg) => {
            assert_eq!(cfg.input, PathBuf::from("in.vcf.gz"));
            assert_eq!(cfg.output, tmp.join("chr1.annotsv.tsv"));
            assert_eq!(cfg.annotation_mode, AnnotationMode::Both);
            assert_eq!(cfg.genome_build, "GRCh38");
            assert_eq!(cfg.overlap, 100.0);
            assert!(cfg.overwrite);
            assert_eq!(cfg.promoter_size, 500);
            assert_eq!(cfg.bracketed_alt_max_size, 10);
            assert_eq!(cfg.bracketed_alt_mode, "ALL");
            assert_eq!(cfg.rank_filter, RankFilter::all());
            assert!(!cfg.fix_upstream_bugs);
        }
        _ => panic!("expected Run action"),
    }
    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn cli_accepts_posix_flags_and_fix_upstream() {
    let tmp = temp_dir("cli_posix");
    fs::create_dir_all(tmp.join("Annotations_Human")).unwrap();
    let act = parse_args([
        "annotsv-rs",
        "--input",
        "cohort.vcf.gz",
        "--output",
        "out.tsv.gz",
        "--annotations-dir",
        tmp.to_str().unwrap(),
        "--annotation-mode",
        "full",
        "--tx",
        "ENSEMBL",
        "--threads",
        "4",
        "--rank-filtering",
        "3-5",
        "--bracketed-alt-max-size",
        "25",
        "--bracketed-alt-mode",
        "DEL,DUP",
        "--fix-upstream-bugs",
    ])
    .unwrap();

    match act {
        CliAction::Run(cfg) => {
            assert_eq!(cfg.annotation_mode, AnnotationMode::Full);
            assert_eq!(cfg.tx, "ENSEMBL");
            assert_eq!(cfg.threads, Some(4));
            assert_eq!(cfg.overlap, 100.0); // matches upstream AnnotSV default
            assert_eq!(cfg.bracketed_alt_max_size, 25);
            assert_eq!(cfg.bracketed_alt_mode, "DEL,DUP");
            assert!(cfg.rank_filter.allows("3"));
            assert!(cfg.rank_filter.allows("4"));
            assert!(cfg.rank_filter.allows("5"));
            assert!(!cfg.rank_filter.allows("1"));
            assert!(!cfg.rank_filter.allows("2"));
            assert!(!cfg.rank_filter.allows("NA"));
            assert!(cfg.fix_upstream_bugs);
        }
        _ => panic!("expected Run action"),
    }

    // Invalid -overlap 0 and -vcf 1 must fail cleanly
    assert!(parse_args([
        "annotsv-rs",
        "-SVinputFile",
        "in.vcf",
        "-annotationsDir",
        tmp.to_str().unwrap(),
        "-overlap",
        "0",
    ])
    .is_err());
    assert!(parse_args([
        "annotsv-rs",
        "-SVinputFile",
        "in.vcf",
        "-annotationsDir",
        tmp.to_str().unwrap(),
        "-vcf",
        "1",
    ])
    .is_err());

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn vcf_parses_seq_symbolic_and_bracketed_svs() {
    let tmp = temp_dir("vcf_types");
    let vcf_path = tmp.join("test.vcf");
    let del_seq = format!("A{}", "C".repeat(10_050)); // >10kb DEL -> converted to <DEL>
    let ins_seq = format!("A{}", "G".repeat(120));
    let vcf_body = format!(
        "##fileformat=VCFv4.2\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n\
         chr1\t1000\tid_bigdel\t{del_seq}\tA\t.\tPASS\tSVTYPE=DEL\tGT\t0|1\t0|0\n\
         chr1\t2000\tid_ins\tA\t{ins_seq}\t.\tPASS\tSVTYPE=INS;SVLEN=120\tGT\t0/0\t1/1\n\
         chr2\t5000\tid_dup\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=15000\tGT\t0/1\t./.\n\
         chr3\t3000\tid_bnd_del\tT\tT[chr3:8000[\t.\tPASS\tSVTYPE=BND\tGT\t0/1\t0/0\n\
         chr3\t8000\tid_bnd_del_mate\tT\t]chr3:3000]T\t.\tPASS\tSVTYPE=BND\tGT\t0/1\t0/0\n\
         chr4\t1000\tid_tra\tA\tA]chr5:9000]\t.\tPASS\tSVTYPE=BND\tGT\t1/0\t0/0\n\
         chr1\t9000\tid_small\tACGT\tA\t.\tPASS\tSVTYPE=DEL;SVLEN=-3\tGT\t0/1\t0/0\n\
         chrUn_KI270442v1\t100\tid_decoy\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=500\tGT\t0/1\t0/0\n"
    );
    fs::write(&vcf_path, vcf_body).unwrap();

    let parsed = parse_vcf(&vcf_path, &VcfParseOptions::default()).unwrap();

    assert_eq!(parsed.sample_names, vec!["S1", "S2"]);
    // bigdel, ins, dup, bnd_del, tra + rescued chr5 TRA mate = 6 annotated;
    // reciprocal mate + small + decoy = 3 unannotated
    assert_eq!(parsed.svs.len(), 6);
    assert_eq!(parsed.unannotated_lines.len(), 3);
    assert!(parsed
        .unannotated_lines
        .iter()
        .any(|u| u == "3_3000_8000_DEL_1: reciprocal breakend (line 7)"));

    let bigdel = parsed.svs.iter().find(|s| s.id_col == "id_bigdel").unwrap();
    assert_eq!(bigdel.alt_col, "<DEL>");
    assert_eq!(bigdel.sv_type, "DEL");
    assert_eq!(bigdel.samples_id, "S1");

    let dup = parsed.svs.iter().find(|s| s.id_col == "id_dup").unwrap();
    assert_eq!(dup.sv_type, "DUP");
    assert_eq!(dup.svlen_str, "10000");
    assert_eq!(dup.samples_id, "S1,S2"); // missingGTinSamplesid=1 includes ./.

    let bnd_del = parsed.svs.iter().find(|s| s.id_col == "id_bnd_del").unwrap();
    assert_eq!(bnd_del.sv_type, "DEL");
    assert_eq!(bnd_del.end_bed, 8000);

    let tra_chr4 = parsed
        .svs
        .iter()
        .find(|s| s.id_col == "id_tra" && s.chrom_str == "4")
        .unwrap();
    assert_eq!(tra_chr4.sv_type, "TRA");
    let tra_chr5 = parsed
        .svs
        .iter()
        .find(|s| s.id_col == "id_tra" && s.chrom_str == "5")
        .unwrap();
    assert_eq!(tra_chr5.sv_type, "TRA");
    assert!(tra_chr5.qual_filter_info.contains(";BNDrescue"));

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn acmg_ranking_core_cases() {
    // 1. Pathogenic HI region deletion (2A via P_loss_coord = +1.00 -> Class 5)
    let f_patho = FullRankInput {
        sv_type_norm: "DEL",
        nb_genes: 1,
        re_gene: "",
        p_loss: true,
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
    let r = rank_sv(&f_patho, &[]);
    assert_eq!(r.acmg_class, "5");
    assert_eq!(r.score_str, "1.0");

    // 2. Intragenic frameshift deletion in HI/morbid gene (2E-1 = +0.90 -> Class 4)
    let mut f_fs = f_patho;
    f_fs.p_loss = false;
    let s_fs = SplitRankInput {
        gene: "BRCA1",
        hi: "3",
        morbid: "yes",
        location: "exon10-exon11",
        location2: "CDS",
        cds_len: 500,
        cds_pct: 12,
        has_p_snvindel: false,
        nb_exons: 22,
        frameshift: "yes",
        pli: "0.99",
        hi_percent: "1.0",
    };
    let r_fs = rank_sv(&f_fs, &[s_fs]);
    assert_eq!(r_fs.acmg_class, "4");
    assert_eq!(r_fs.score_str, "0.9");

    // 3. Common benign deletion (1B -0.60 + 2F/4O -1.00 = -1.60 -> Class 1)
    let mut f_benign = f_fs;
    f_benign.b_loss = true;
    f_benign.nb_genes = 0;
    let r_b = rank_sv(&f_benign, &[]);
    assert_eq!(r_b.acmg_class, "1");
    assert_eq!(r_b.score_str, "-1.6");

    // 4. Insertion -> unranked (NA)
    let mut f_ins = f_benign;
    f_ins.sv_type_norm = "INS";
    let r_i = rank_sv(&f_ins, &[]);
    assert_eq!(r_i.acmg_class, "NA");
    assert!(r_i.score_str.is_empty());

    // 5. Issue #341: 2B loss closing parenthesis (v3.5.10 parity vs --fix-upstream-bugs)
    let mut f_2b = f_ins;
    f_2b.sv_type_norm = "DEL";
    f_2b.b_loss = false;
    f_2b.nb_genes = 1;
    f_2b.po_p_loss = true;
    let r_2b_3510 = rank_sv_with_opts(&f_2b, &[], false, false);
    assert!(r_2b_3510
        .criteria
        .contains("2B (cf po_P_loss_source, HI, OMIM_morbid, +0.00;"));
    let r_2b_fixed = rank_sv_with_opts(&f_2b, &[], true, false);
    assert!(r_2b_fixed
        .criteria
        .contains("2B (cf po_P_loss_source, HI, OMIM_morbid, +0.00);"));
}

#[test]
fn empty_standard_contig_vcf_still_writes_valid_header() {
    let tmp = temp_dir("empty_vcf");
    let genes_dir = tmp.join("Annotations_Human/Genes/GRCh38");
    fs::create_dir_all(&genes_dir).unwrap();
    fs::write(
        genes_dir.join("genes.RefSeq.sorted.bed"),
        "1\t1000\t2000\t+\tGENE1\tNM_000001\t1100\t1900\t1000,1500,\t1200,2000,\n",
    )
    .unwrap();

    let vcf_path = tmp.join("chrOther.vcf");
    fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chrUn_GL000220v1\t100\tid1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=500\tGT\t0/1\n",
    )
    .unwrap();

    let db = AnnotSvDb::load(&tmp, "GRCh38", "RefSeq", 500, 0.01).unwrap();
    let vcf = parse_vcf(&vcf_path, &VcfParseOptions::default()).unwrap();

    let out_tsv = tmp.join("chrOther.annotsv.tsv");
    let (full, split) = annotate_all(
        &db,
        &vcf,
        AnnotateOptions {
            sv_min_size: 50,
            annotation_mode: AnnotationMode::Both,
            re_select1: true,
            re_select2: true,
            sv_input_info: true,
            rank_filter: RankFilter::all(),
            fix_upstream_bugs: false,
        },
        &out_tsv,
    )
    .unwrap();

    assert_eq!((full, split), (0, 0));
    let content = fs::read_to_string(&out_tsv).unwrap();
    assert!(content.starts_with("AnnotSV_ID\tSV_chrom\tSV_start\t"));
    assert!(tmp.join("chrOther.annotsv.unannotated.tsv").exists());

    // Second run with 0 unannotated lines must remove stale .unannotated.tsv
    let clean_vcf_path = tmp.join("clean.vcf");
    fs::write(
        &clean_vcf_path,
        "##fileformat=VCFv4.2\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr1\t1000\tid1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=2000\tGT\t0/1\n",
    )
    .unwrap();
    let vcf2 = parse_vcf(&clean_vcf_path, &VcfParseOptions::default()).unwrap();
    annotate_all(
        &db,
        &vcf2,
        AnnotateOptions {
            sv_min_size: 50,
            annotation_mode: AnnotationMode::Both,
            re_select1: true,
            re_select2: true,
            sv_input_info: true,
            rank_filter: RankFilter::all(),
            fix_upstream_bugs: false,
        },
        &out_tsv,
    )
    .unwrap();
    assert!(!tmp.join("chrOther.annotsv.unannotated.tsv").exists());

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn bed_input_parses_and_annotates() {
    let tmp = temp_dir("bed_input");
    let genes_dir = tmp.join("Annotations_Human/Genes/GRCh38");
    fs::create_dir_all(&genes_dir).unwrap();
    fs::write(
        genes_dir.join("genes.RefSeq.sorted.bed"),
        "17\t43044294\t43125483\t-\tBRCA1\tNM_007294\t43045677\t43124096\t43044294,43124000,\t43045800,43125483,\n",
    )
    .unwrap();

    let bed_path = tmp.join("svs.bed");
    fs::write(&bed_path, "chr17\t43044294\t43125483\tDEL\tPATIENT1\n").unwrap();

    let db = AnnotSvDb::load(&tmp, "GRCh38", "RefSeq", 500, 0.01).unwrap();
    let parsed = parse_input(
        &bed_path,
        &VcfParseOptions {
            svt_bed_col: Some(4),
            samplesid_bed_col: Some(5),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(parsed.svs.len(), 1);
    assert_eq!(parsed.svs[0].annotsv_id, "17_43044295_43125483_DEL_1");
    assert_eq!(parsed.svs[0].svlen_str, "-81189");

    let out_tsv = tmp.join("svs.annotated.tsv");
    let (full, split) = annotate_all(
        &db,
        &parsed,
        AnnotateOptions {
            sv_min_size: 50,
            annotation_mode: AnnotationMode::Both,
            re_select1: true,
            re_select2: true,
            sv_input_info: true,
            rank_filter: RankFilter::all(),
            fix_upstream_bugs: false,
        },
        &out_tsv,
    )
    .unwrap();
    assert_eq!((full, split), (1, 1));
    let content = fs::read_to_string(&out_tsv).unwrap();
    assert!(content.starts_with(
        "AnnotSV_ID\tSV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tSamples_ID\tAnnotation_mode\t"
    ));
    assert!(content.contains("BRCA1"));

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn symbolic_ins_disambiguates_and_cipos_updates_svlen() {
    let tmp = temp_dir("sym_ins_ci");
    let vcf_path = tmp.join("test.vcf");
    fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr2\t500000\tins1\tN\t<INS>\t.\tPASS\tSVTYPE=INS;END=500000;SVLEN=250;SVINSSEQ=ACGTACGT\tGT\t0/1\n\
         chr2\t500000\tins2\tN\t<INS>\t.\tPASS\tSVTYPE=INS;END=500000;SVLEN=400\tGT\t0/1\n\
         chr1\t25265477\tcidel\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=25335799;CIPOS=-50,50;CIEND=-50,50\tGT\t0/1\n\
         chr1\t100000\tins_ci\tN\t<INS>\t.\tPASS\tSVTYPE=INS;END=100000;SVLEN=500;CIPOS=-10,10;CIEND=-10,10\tGT\t0/1\n\
         chr1\t200000\tdel_ciend\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=210000;SVLEN=-10000;CIEND=-50,50\tGT\t0/1\n",
    )
    .unwrap();

    // Default v3.5.10 mode
    let parsed = parse_vcf(&vcf_path, &VcfParseOptions::default()).unwrap();
    let ins_ids: Vec<&str> = parsed
        .svs
        .iter()
        .filter(|s| s.chrom_str == "2" && s.sv_type == "INS")
        .map(|s| s.annotsv_id.as_str())
        .collect();
    assert_eq!(ins_ids, vec!["2_500000_500000_INS_1", "2_500000_500000_INS_2"]);

    let cidel = parsed.svs.iter().find(|s| s.id_col == "cidel").unwrap();
    assert_eq!(cidel.annotsv_id, "1_25265427_25335849_DEL_1");
    assert_eq!(cidel.svlen_str, "-70423");

    // INS with negative CIPOS misses g_SVLEN in v3.5.10 -> empty SV_length
    let ins_ci = parsed.svs.iter().find(|s| s.id_col == "ins_ci").unwrap();
    assert_eq!(ins_ci.svlen_str, "");

    // CIEND-only DEL preserves INFO/SVLEN (-10000) in BOTH modes
    let del_ciend = parsed.svs.iter().find(|s| s.id_col == "del_ciend").unwrap();
    assert_eq!(del_ciend.svlen_str, "-10000");

    // --fix-upstream-bugs mode preserves INS SVLEN and CIEND-only DEL SVLEN
    let parsed_fix = parse_vcf(
        &vcf_path,
        &VcfParseOptions {
            fix_upstream_bugs: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(
        parsed_fix
            .svs
            .iter()
            .find(|s| s.id_col == "ins_ci")
            .unwrap()
            .svlen_str,
        "500"
    );
    assert_eq!(
        parsed_fix
            .svs
            .iter()
            .find(|s| s.id_col == "del_ciend")
            .unwrap()
            .svlen_str,
        "-10000"
    );

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn vcf_tra_bracketed_ins_rescue_cap_cn_and_alignment() {
    let tmp = temp_dir("vcf_bnd_tra");
    let vcf_path = tmp.join("complex.vcf");
    let ins60 = format!("T{}[chr13:53040042[", "A".repeat(60));
    let sbe = format!(".{}", "C".repeat(60));
    let vcf_body = format!(
        "##fileformat=VCFv4.2\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr2\t321682\tsym_tra\tT\t<TRA>\t.\tPASS\tSVTYPE=BND;CHR2=chr13;END=123456\tGT\t0/1\n\
         chr13\t53040041\tsq_ins\tT\t{ins60}\t.\tPASS\tSVTYPE=BND\tGT\t0/1\n\
         chr12\t5000\torphan_del\tT\t]chr12:3000]T\t.\tPASS\tSVTYPE=BND;CIPOS=-1,1;CIEND=-5,5\tGT\t0/1\n\
         chr2\t1000000\tbig_dup\tT\t]chr2:15000000]T\t.\tPASS\tSVTYPE=BND\tGT\t0/1\n\
         chr3\t3000\tsmall_inv\tT\tT]chr3:3030]\t.\tPASS\tSVTYPE=BND\tGT\t0/1\n\
         chr1\t10000\tprefixed_ci\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=20000EXTRA=FOO;gridss_CIPOS=-25,25;gridss_CIEND=-10,30\tGT\t0/1\n\
         chr1\t50000\tmulti_cn\tG\t<CN2>,<CN3>,<CN4>\t.\tPASS\tSVTYPE=CNV;END=60000\tGT\t0/1\n\
         chr1\t70000\tsym_mei\tN\t<MEI>\t.\tPASS\tSVTYPE=MEI;SVLEN=300\tGT\t0/1\n\
         chr2\t90000\tgridss_sbe\tT\t{sbe}\t.\tPASS\tSVTYPE=BND\tGT\t0/1\n"
    );
    fs::write(&vcf_path, vcf_body).unwrap();

    let parsed = parse_vcf(&vcf_path, &VcfParseOptions::default()).unwrap();

    // 1. Symbolic <TRA>
    let sym_tra = parsed.svs.iter().find(|s| s.id_col == "sym_tra").unwrap();
    assert_eq!(sym_tra.annotsv_id, "2_321682_321682_TRA_1");
    assert_eq!(sym_tra.pos_bed, 321681);
    assert_eq!(sym_tra.end_bed, 321682);
    assert_eq!(sym_tra.alt_col, "<TRA>_13_321682");
    assert!(sym_tra.qual_filter_info.contains("CHR2=13"));

    // 2. Square-bracketed INS
    let sq_ins = parsed.svs.iter().find(|s| s.id_col == "sq_ins").unwrap();
    assert_eq!(sq_ins.sv_type, "INS");
    assert_eq!(sq_ins.svlen_str, "60");
    assert_eq!(sq_ins.pos_bed, 53040040);
    assert_eq!(sq_ins.end_bed, 53040041);

    // 3. Orphan reciprocal DEL rescued with swapped CIPOS/CIEND
    let orphan = parsed.svs.iter().find(|s| s.id_col == "orphan_del").unwrap();
    assert_eq!(orphan.sv_type, "DEL");
    assert_eq!(orphan.pos_bed, 2994); // 3000 - 1 + (-5) from swapped CIEND
    assert_eq!(orphan.end_bed, 5001); // 5000 + 1 from swapped CIPOS
    assert!(orphan.qual_filter_info.contains(";BNDrescue"));

    // 4. >10 Mb bracketed DUP downgraded to BND
    let big_dup = parsed.svs.iter().find(|s| s.id_col == "big_dup").unwrap();
    assert_eq!(big_dup.sv_type, "BND");
    assert_eq!(big_dup.svlen_str, "0");
    assert_eq!(big_dup.end_bed, 1_000_000);

    // 5. Small bracketed INV (< SVminSize) NOT filtered out
    let small_inv = parsed.svs.iter().find(|s| s.id_col == "small_inv").unwrap();
    assert_eq!(small_inv.sv_type, "INV");
    assert_eq!(small_inv.svlen_str, "30");

    // 6. Malformed END=20000EXTRA=FOO + prefixed gridss_CIPOS/CIEND
    let pref = parsed.svs.iter().find(|s| s.id_col == "prefixed_ci").unwrap();
    assert_eq!(pref.pos_bed, 9974); // 10000 - 1 - 25
    assert_eq!(pref.end_bed, 20030); // 20000 + 30

    // 7. Multi-allelic <CN2>,<CN3>,<CN4> -> DUP; <MEI> -> INS
    let cn = parsed.svs.iter().find(|s| s.id_col == "multi_cn").unwrap();
    assert_eq!(cn.sv_type, "DUP");
    assert_eq!(cn.svlen_str, "10000");
    let mei = parsed.svs.iter().find(|s| s.id_col == "sym_mei").unwrap();
    assert_eq!(mei.sv_type, "INS");
    assert_eq!(mei.alt_col, "<MEI>_300");

    // 8. GRIDSS single breakend -> empty SV_length
    let sbe_sv = parsed.svs.iter().find(|s| s.id_col == "gridss_sbe").unwrap();
    assert_eq!(sbe_sv.svlen_str, "");

    // 9. normalize_sv_type checks
    assert_eq!(normalize_sv_type("<CN3>"), "DUP");
    assert_eq!(normalize_sv_type("CNV_<CN0>"), "DEL");
    assert_eq!(normalize_sv_type("LINE"), "INS");
    assert_eq!(normalize_sv_type("TRN"), "TRA");
    assert_eq!(normalize_sv_type("BND"), "");

    // 10. Headerless VCF must error; 9-col header with 10-col data aligns to 9 cols
    let bad_vcf = tmp.join("no_header.vcf");
    fs::write(&bad_vcf, "chr1\t1000\tid1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5000\tGT\t0/1\n")
        .unwrap();
    assert!(parse_vcf(&bad_vcf, &VcfParseOptions::default()).is_err());

    let nine_hdr = tmp.join("nine_hdr.vcf");
    fs::write(
        &nine_hdr,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\n\
         chr1\t1000\tid1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5000\tGT\t0/1\n",
    )
    .unwrap();
    let parsed9 = parse_vcf(&nine_hdr, &VcfParseOptions::default()).unwrap();
    assert!(parsed9.sample_names.is_empty());
    assert_eq!(parsed9.svs[0].format_and_samples, "GT"); // dropped unnamed 10th col

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn rank_filtering_zerolen_db_dynamic_promoter_and_fix_upstream_pob() {
    let tmp = temp_dir("end_to_end_fixes");
    let human = tmp.join("Annotations_Human");
    fs::create_dir_all(human.join("Genes/GRCh38")).unwrap();
    fs::create_dir_all(human.join("FtIncludedInSV/PathogenicSV/GRCh38")).unwrap();
    fs::create_dir_all(human.join("SVincludedInFt/BenignSV/GRCh38")).unwrap();
    fs::create_dir_all(human.join("FtIncludedInSV/RegulatoryElements/GRCh38")).unwrap();
    fs::create_dir_all(human.join("Gene-based/ClinGen")).unwrap();

    // Genes: G1 (HI=3, + strand TSS at 50000), G2/G3 (multi-gene benign SV at 100000..110000), G4 (chr9 for Class 5 test)
    fs::write(
        human.join("Genes/GRCh38/genes.RefSeq.sorted.bed"),
        "1\t50000\t60000\t+\tG1\tNM_000001\t51000\t59000\t50000,55000,\t52000,60000,\n\
         1\t100000\t104000\t+\tG2\tNM_000002\t101000\t103000\t100000,\t104000,\n\
         1\t105000\t109000\t+\tG3\tNM_000003\t106000\t108000\t105000,\t109000,\n\
         9\t50\t200\t+\tG4\tNM_000004\t60\t190\t50,\t200,\n",
    )
    .unwrap();
    fs::write(
        human.join("Gene-based/ClinGen/20250422_ClinGenAnnotations.tsv"),
        "Gene\tHI\tTS\nG1\t3\t0\n",
    )
    .unwrap();

    // Zero-length pathogenic loss at (20000, 20000) + two patho losses for pre-+1 coord sort test (9:1-100 vs 9:10000-20000)
    fs::write(
        human.join("FtIncludedInSV/PathogenicSV/GRCh38/pathogenic_Loss_SV_GRCh38.sorted.bed"),
        "1\t20000\t20000\tPhen0\t\tdbVar:zero\t1:20000-20000\n\
         9\t1\t100\tPhenA\t\tdbVar:A\t9:1-100\n\
         9\t10000\t20000\tPhenB\t\tdbVar:B\t9:10000-20000\n",
    )
    .unwrap();

    // Benign Gain covering multi-gene G2;G3 + zero-length benign INS at (30000, 30000)
    fs::write(
        human.join("SVincludedInFt/BenignSV/GRCh38/benign_Gain_SV_GRCh38.sorted.bed"),
        "1\t99000\t110000\t1\t1\tdbVar\t1:99000-110000\t0.05\n",
    )
    .unwrap();
    fs::write(
        human.join("SVincludedInFt/BenignSV/GRCh38/overlappedGenes_RefSeq_in_benign_Gain_SV_GRCh38.tsv"),
        "1:99000-110000\tG2;G3\n",
    )
    .unwrap();
    fs::write(
        human.join("SVincludedInFt/BenignSV/GRCh38/benign_Ins_SV_GRCh38.sorted.bed"),
        "1\t30000\t30000\t1\t1\t1000g\t1:30000-30000\t0.05\n",
    )
    .unwrap();

    // Load with promoterSize=1500 (NOT prebuilt on disk -> dynamically generated in memory!)
    let db = AnnotSvDb::load(&tmp, "GRCh38", "RefSeq", 1500, 0.01).unwrap();

    let vcf_path = tmp.join("cases.vcf");
    fs::write(
        &vcf_path,
        "##fileformat=VCFv4.2\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr1\t20001\tzerolen_start\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=21000\tGT\t0/1\n\
         chr1\t30001\tzerolen_bins\tN\t<INS>\t.\tPASS\tSVTYPE=INS;END=30001;SVLEN=100\tGT\t0/1\n\
         chr1\t49001\tprom_1500\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=49200\tGT\t0/1\n\
         chr1\t98000\tdup_multigene\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=109500\tGT\t0/1\n\
         chr9\t1\tcoord_sort\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=30000\tGT\t0/1\n",
    )
    .unwrap();

    // Run 1: default mode (all classes)
    let vcf = parse_vcf(&vcf_path, &VcfParseOptions::default()).unwrap();
    let out_default = tmp.join("default.tsv");
    annotate_all(
        &db,
        &vcf,
        AnnotateOptions {
            sv_min_size: 50,
            annotation_mode: AnnotationMode::Both,
            re_select1: true,
            re_select2: true,
            sv_input_info: true,
            rank_filter: RankFilter::all(),
            fix_upstream_bugs: false,
        },
        &out_default,
    )
    .unwrap();
    let txt = fs::read_to_string(&out_default).unwrap();
    let lines: Vec<Vec<&str>> = txt.lines().map(|l| l.split('\t').collect()).collect();
    let hdr = &lines[0];
    let col = |name: &str| hdr.iter().position(|&h| h == name).unwrap();

    // Verify zero-length pathogenic loss at pos_bed == 20000 does NOT falsely match
    let row_zstart = lines
        .iter()
        .find(|r| r[col("ID")] == "zerolen_start" && r[col("Annotation_mode")] == "full")
        .unwrap();
    assert_eq!(row_zstart[col("P_loss_source")], "");

    // Verify zero-length benign INS at (30000, 30000) DOES match [30000, 30001)
    let row_zbins = lines
        .iter()
        .find(|r| r[col("ID")] == "zerolen_bins" && r[col("Annotation_mode")] == "full")
        .unwrap();
    assert_eq!(row_zbins[col("B_ins_source")], "1000g");

    // Verify dynamic 1500bp promoter generation populates RE_gene for SV 800-1000bp upstream of G1
    let row_prom = lines
        .iter()
        .find(|r| r[col("ID")] == "prom_1500" && r[col("Annotation_mode")] == "full")
        .unwrap();
    assert_eq!(row_prom[col("RE_gene")], "G1 (HI=3/RE=RefSeq_promoter)");

    // Verify P_loss_coord sorted before +1 shift (`9:2-100;9:10001-20000`, NOT `9:10001-20000;9:2-100`)
    let row_sort = lines
        .iter()
        .find(|r| r[col("ID")] == "coord_sort" && r[col("Annotation_mode")] == "full")
        .unwrap();
    assert_eq!(row_sort[col("P_loss_coord")], "9:2-100;9:10001-20000");

    // Run 2: --fix-upstream-bugs splits `;` in overlappedGenes -> po_B_gain_allG + Class 1!
    let vcf_fix = parse_vcf(
        &vcf_path,
        &VcfParseOptions {
            fix_upstream_bugs: true,
            ..Default::default()
        },
    )
    .unwrap();
    let out_fix = tmp.join("fix.tsv");
    annotate_all(
        &db,
        &vcf_fix,
        AnnotateOptions {
            sv_min_size: 50,
            annotation_mode: AnnotationMode::Both,
            re_select1: true,
            re_select2: true,
            sv_input_info: true,
            rank_filter: RankFilter::all(),
            fix_upstream_bugs: true,
        },
        &out_fix,
    )
    .unwrap();
    let txt_fix = fs::read_to_string(&out_fix).unwrap();
    let lines_fix: Vec<Vec<&str>> = txt_fix.lines().map(|l| l.split('\t').collect()).collect();
    let row_dup = lines_fix
        .iter()
        .find(|r| r[col("ID")] == "dup_multigene" && r[col("Annotation_mode")] == "full")
        .unwrap();
    assert_eq!(row_dup[col("po_B_gain_allG_source")], "dbVar");
    assert_eq!(row_dup[col("po_B_gain_allG_coord")], "1:99001-110000");
    assert_eq!(row_dup[col("ACMG_class")], "1");

    // Run 3: -rankFiltering 5 keeps ONLY Class 5 (coord_sort: 1 full + 1 split for G4)
    let out_rf = tmp.join("rf5.tsv");
    let (f5, s5) = annotate_all(
        &db,
        &vcf,
        AnnotateOptions {
            sv_min_size: 50,
            annotation_mode: AnnotationMode::Both,
            re_select1: true,
            re_select2: true,
            sv_input_info: true,
            rank_filter: RankFilter::parse("5").unwrap(),
            fix_upstream_bugs: false,
        },
        &out_rf,
    )
    .unwrap();
    assert_eq!((f5, s5), (1, 1));
    let txt_rf = fs::read_to_string(&out_rf).unwrap();
    assert!(txt_rf.contains("coord_sort"));
    assert!(!txt_rf.contains("zerolen_bins"));

    // Run 4: -rankFiltering NA keeps ONLY NA (zerolen_bins INS)
    let out_na = tmp.join("rf_na.tsv");
    let (fna, sna) = annotate_all(
        &db,
        &vcf,
        AnnotateOptions {
            sv_min_size: 50,
            annotation_mode: AnnotationMode::Both,
            re_select1: true,
            re_select2: true,
            sv_input_info: true,
            rank_filter: RankFilter::parse("NA").unwrap(),
            fix_upstream_bugs: false,
        },
        &out_na,
    )
    .unwrap();
    assert_eq!((fna, sna), (1, 0));
    let txt_na = fs::read_to_string(&out_na).unwrap();
    assert!(txt_na.contains("zerolen_bins"));
    assert!(!txt_na.contains("coord_sort"));

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn bed_header_renaming_whitespace_delimiters_and_errors() {
    let tmp = temp_dir("bed_fixes");
    let bed_path = tmp.join("hdr.bed");
    fs::write(
        &bed_path,
        "#chrom\tstart\tend\tsamplesNames\tSV type\n\
         chr1\t100000\t100000\tS1;S2\t <INS> \n\
         chr1\t200000\t205000\tS1|S2\tDEL \n\
         chr1\t200000\t205000\tS3/S4\tDEL\n",
    )
    .unwrap();

    // 1. Explicit -svtBEDcol 5 -samplesidBEDcol 4 renames headers, trims, normalizes delimiters, reuses _1
    let parsed = parse_bed(
        &bed_path,
        &VcfParseOptions {
            svt_bed_col: Some(5),
            samplesid_bed_col: Some(4),
            ..Default::default()
        },
    )
    .unwrap();
    match &parsed.kind {
        annotsv_rs::vcf::InputKind::Bed {
            extra_headers,
            has_svt_col,
        } => {
            assert_eq!(extra_headers, &vec!["Samples_ID", "SV_type"]);
            assert!(*has_svt_col);
        }
        _ => panic!("expected Bed"),
    }
    assert_eq!(parsed.svs[0].end_bed, 100000); // zero-length BED preserved
    assert_eq!(parsed.svs[0].sv_type, "<INS>"); // trimmed
    assert_eq!(parsed.svs[0].samples_id, "S1,S2"); // delimiter normalized
    assert_eq!(parsed.svs[1].annotsv_id, "1_200001_205000_DEL_1");
    assert_eq!(parsed.svs[2].annotsv_id, "1_200001_205000_DEL_1"); // duplicate BED reuses _1
    assert_eq!(parsed.svs[1].samples_id, "S1,S2");
    assert_eq!(parsed.svs[2].samples_id, "S3,S4");

    // 2. Omitting -svtBEDcol must NOT auto-detect SV_type
    let parsed_no_svt = parse_bed(&bed_path, &VcfParseOptions::default()).unwrap();
    match &parsed_no_svt.kind {
        annotsv_rs::vcf::InputKind::Bed { has_svt_col, .. } => assert!(!*has_svt_col),
        _ => panic!("expected Bed"),
    }
    assert!(parsed_no_svt.svs.iter().all(|s| s.sv_type.is_empty()));

    // 3. Space-separated BED must fail with error
    let space_bed = tmp.join("space.bed");
    fs::write(&space_bed, "1 1000 5000 DEL\n").unwrap();
    assert!(parse_bed(&space_bed, &VcfParseOptions::default()).is_err());

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn nextflow_cli_ergonomics_bgz_parallel_gzip_and_chrom_mask() {
    use annotsv_rs::db::{ChromMask, DbLoadOptions};
    use annotsv_rs::index::{chrom_to_id, ORDERED_CHROMS};
    use flate2::read::MultiGzDecoder;
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::{Read, Write};

    let tmp = temp_dir("nextflow_ergonomics");
    let human = tmp.join("Annotations_Human");
    fs::create_dir_all(human.join("Genes/GRCh38")).unwrap();
    fs::create_dir_all(human.join("BreakpointsAnnotations/GCcontent/GRCh38")).unwrap();
    fs::create_dir_all(human.join("BreakpointsAnnotations/Repeat/GRCh38")).unwrap();
    fs::create_dir_all(human.join("FtIncludedInSV/PathogenicSV/GRCh38")).unwrap();

    // 1. CLI ergonomics: bare -outputFile appends .tsv, hg38/hg19 aliases normalize, -typeOfAnnotation & -overwrite accepted
    let act = parse_args([
        "AnnotSV",
        "-SVinputFile",
        "sample.vcf.bgz",
        "-outputDir",
        tmp.to_str().unwrap(),
        "-outputFile",
        "sample_prefix",
        "-annotationsDir",
        tmp.to_str().unwrap(),
        "-genomeBuild",
        "hg38",
        "-typeOfAnnotation",
        "both",
        "-overwrite",
        "1",
    ])
    .unwrap();
    match act {
        CliAction::Run(cfg) => {
            assert_eq!(cfg.output, tmp.join("sample_prefix.tsv"));
            assert_eq!(cfg.genome_build, "GRCh38");
            assert_eq!(cfg.annotation_mode, AnnotationMode::Both);
        }
        _ => panic!("expected Run"),
    }
    let act_hg19 = parse_args([
        "AnnotSV",
        "-SVinputFile",
        "s.vcf",
        "-outputFile",
        "out.annotated.tsv.gz",
        "-annotationsDir",
        tmp.to_str().unwrap(),
        "-genomeBuild",
        "hg19",
    ])
    .unwrap();
    match act_hg19 {
        CliAction::Run(cfg) => {
            assert_eq!(cfg.output, PathBuf::from("out.annotated.tsv.gz"));
            assert_eq!(cfg.genome_build, "GRCh37");
        }
        _ => panic!("expected Run"),
    }

    // 2. Mini DB across chr1 and chr2 including FASTA + .fai (tests pread FastaGcIndex) & RepeatTrack
    fs::write(
        human.join("Genes/GRCh38/genes.RefSeq.sorted.bed"),
        "1\t1000\t2000\t+\tGENE1\tNM_000001\t1100\t1900\t1000,\t2000,\n\
         2\t100\t300\t+\tGENE2\tNM_000002\t120\t280\t100,\t300,\n",
    )
    .unwrap();
    fs::write(
        human.join("BreakpointsAnnotations/Repeat/GRCh38/20240216_Repeat.sorted.bed"),
        "1\t950\t1050\tAluSx\t100\t+\n\
         2\t50\t150\tL1PA2\t200\t-\n",
    )
    .unwrap();
    fs::write(
        human.join("FtIncludedInSV/PathogenicSV/GRCh38/pathogenic_Loss_SV_GRCh38.sorted.bed"),
        "2\t120\t250\tPhen2\t\tdbVar:2\t2:120-250\n",
    )
    .unwrap();

    // Build 400 bp chr2 FASTA (50 bases/line, alternating GC/AT + N) with matching .fai
    let line_gc = format!("{}\n", "GC".repeat(25)); // 50 bp, 100% GC
    let line_at = format!("{}\n", "AT".repeat(25)); // 50 bp, 0% GC
    let line_n = format!("{}{}\n", "G".repeat(40), "N".repeat(10)); // 50 bp, 40 GC + 10 N
    let fasta_body = format!(
        ">chr2\n{line_gc}{line_at}{line_gc}{line_n}{line_at}{line_gc}{line_at}{line_gc}"
    );
    fs::write(
        human.join("BreakpointsAnnotations/GCcontent/GRCh38/GRCh38_chromFa.fasta"),
        &fasta_body,
    )
    .unwrap();
    // ">chr2\n" is 6 bytes, 8 lines * 50 bases = 400 bp, line_bases=50, line_bytes=51
    fs::write(
        human.join("BreakpointsAnnotations/GCcontent/GRCh38/GRCh38_chromFa.fasta.fai"),
        "chr2\t400\t6\t50\t51\n",
    )
    .unwrap();

    // 3. Write a gzipped .vcf.bgz input (tests magic-byte gzip detection)
    let vcf_text = "##fileformat=VCFv4.2\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
        chr2\t101\tsv_chr2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=300\tGT\t0/1\n";
    let bgz_path = tmp.join("chr2.vcf.bgz");
    {
        let mut enc = GzEncoder::new(fs::File::create(&bgz_path).unwrap(), Compression::fast());
        enc.write_all(vcf_text.as_bytes()).unwrap();
        enc.finish().unwrap();
    }

    let parsed = parse_input(&bgz_path, &VcfParseOptions::default()).unwrap();
    assert_eq!(parsed.svs.len(), 1);

    // 4. Compare full DB (.tsv) vs chr2-filtered DB (.tsv.gz parallel gzip output)
    let db_full = AnnotSvDb::load(&tmp, "GRCh38", "RefSeq", 500, 0.01).unwrap();
    let mut mask: ChromMask = [false; ORDERED_CHROMS.len()];
    mask[chrom_to_id("chr2").unwrap()] = true;
    let db_chr2 = AnnotSvDb::load_with_options(
        &tmp,
        "GRCh38",
        "RefSeq",
        500,
        0.01,
        DbLoadOptions {
            chrom_mask: Some(mask),
            load_benign_genes: false,
        },
    )
    .unwrap();

    let ann_opts = AnnotateOptions {
        sv_min_size: 50,
        annotation_mode: AnnotationMode::Both,
        re_select1: true,
        re_select2: true,
        sv_input_info: true,
        rank_filter: RankFilter::all(),
        fix_upstream_bugs: false,
    };

    let out_plain = tmp.join("full.tsv");
    let out_gz = tmp.join("filtered.tsv.gz");
    annotate_all(&db_full, &parsed, ann_opts, &out_plain).unwrap();
    annotate_all(&db_chr2, &parsed, ann_opts, &out_gz).unwrap();

    let plain_bytes = fs::read(&out_plain).unwrap();
    let mut gz_decoded = Vec::new();
    MultiGzDecoder::new(fs::File::open(&out_gz).unwrap())
        .read_to_end(&mut gz_decoded)
        .unwrap();
    assert_eq!(plain_bytes, gz_decoded);

    let txt = String::from_utf8(plain_bytes).unwrap();
    // Verify GC_content_left ([0, 200): 50 GC + 0 + 50 GC + 40 GC + 10 N = 140/200 = 0.700 (10 N))
    assert!(txt.contains("0.700 (10 N)"));
    assert!(txt.contains("L1PA2"));
    assert!(txt.contains("GENE2"));

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn cli_fails_fast_on_unsupported_flags_invalid_values_and_overwrite() {
    use std::process::Command;

    let tmp = temp_dir("cli_fail_fast");
    let ann_dir = tmp.to_str().unwrap();
    fs::create_dir_all(tmp.join("Annotations_Human")).unwrap();

    // Unsupported or out-of-range flags must fail fast rather than silently degrading
    let failing_cases: &[&[&str]] = &[
        &["-overlap", "70"],
        &["-overlap", "0"],
        &["-overlap", "NaN"],
        &["-hpo", "HP:0001250"],
        &["-snvIndelFiles", "sample.snv.vcf.gz"],
        &["-candidateSnvIndelFiles", "cand.snv.vcf.gz"],
        &["-outputFile", "out.tsv.bgz"],
        &["-genomeBuild", "mm10"],
        &["-benignAF", "-0.1"],
        &["-benignAF", "1.5"],
        &["-benignAF", "NaN"],
        &["-bracketedAltMode", "BOGUS"],
        &["-metrics", "fr"],
        &["-vcf", "1"],
    ];

    for extra in failing_cases {
        let mut args = vec!["annotsv-rs", "-SVinputFile", "in.vcf", "-annotationsDir", ann_dir];
        args.extend_from_slice(extra);
        assert!(
            parse_args(args).is_err(),
            "expected parse_args to reject {extra:?}"
        );
    }

    // Empty optional wrapper strings (-hpo "", -snvIndelFiles "") remain accepted
    let ok_empty = parse_args([
        "annotsv-rs",
        "-SVinputFile",
        "in.vcf",
        "-annotationsDir",
        ann_dir,
        "-hpo",
        "",
        "-snvIndelFiles",
        "",
        "-candidateSnvIndelFiles",
        "",
        "-overwrite",
        "0",
    ])
    .unwrap();
    match ok_empty {
        CliAction::Run(cfg) => assert!(!cfg.overwrite),
        _ => panic!("expected Run action"),
    }

    // End-to-end binary checks: --version provenance & -overwrite 0 enforcement
    let bin = env!("CARGO_BIN_EXE_annotsv-rs");
    let ver = Command::new(bin).arg("--version").output().unwrap();
    assert!(ver.status.success());
    let ver_str = String::from_utf8(ver.stdout).unwrap();
    assert!(ver_str.contains("annotsv-rs"));
    assert!(ver_str.contains("AnnotSV 3.5.10 compatible"));

    let existing_out = tmp.join("existing.annotated.tsv");
    fs::write(&existing_out, "keep-me\n").unwrap();
    let vcf_path = tmp.join("in.vcf");
    fs::write(
        &vcf_path,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    )
    .unwrap();
    let ow = Command::new(bin)
        .args([
            "-SVinputFile",
            vcf_path.to_str().unwrap(),
            "-outputFile",
            existing_out.to_str().unwrap(),
            "-annotationsDir",
            ann_dir,
            "-overwrite",
            "0",
        ])
        .output()
        .unwrap();
    assert!(!ow.status.success());
    assert_eq!(fs::read_to_string(&existing_out).unwrap(), "keep-me\n");

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn vcf_sites_only_8col_single_cn_haploid_gt_and_bgz_rejection() {
    let tmp = temp_dir("vcf_safety_fixes");
    let genes_dir = tmp.join("Annotations_Human/Genes/GRCh38");
    fs::create_dir_all(&genes_dir).unwrap();
    fs::write(
        genes_dir.join("genes.RefSeq.sorted.bed"),
        "1\t1000\t20000\t+\tGENE1\tNM_000001\t1100\t19000\t1000,15000,\t5000,20000,\n",
    )
    .unwrap();

    // 1. Standard 8-column sites-only VCF (no FORMAT column) + single-allelic <CN0>..<CN3>
    let sites_vcf = tmp.join("sites_only.vcf");
    fs::write(
        &sites_vcf,
        "##fileformat=VCFv4.2\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t2000\tcn0_del\tN\t<CN0>\t.\tPASS\tSVTYPE=CNV;END=12000\n\
         chr1\t2000\tcn1_del\tN\t<CN1>\t.\tPASS\tSVTYPE=CNV;END=12000\n\
         chr1\t2000\tcn2_dup\tN\t<CN2>\t.\tPASS\tSVTYPE=CNV;END=12000\n\
         chr1\t2000\tcn3_dup\tN\t<CN3>\t.\tPASS\tSVTYPE=CNV;END=12000\n",
    )
    .unwrap();

    let parsed = parse_vcf(&sites_vcf, &VcfParseOptions::default()).unwrap();
    assert_eq!(parsed.svs.len(), 4);
    assert!(parsed.sample_names.is_empty());
    assert_eq!(
        parsed.svs.iter().find(|s| s.id_col == "cn0_del").unwrap().sv_type,
        "DEL"
    );
    assert_eq!(
        parsed.svs.iter().find(|s| s.id_col == "cn1_del").unwrap().sv_type,
        "DEL"
    );
    assert_eq!(
        parsed.svs.iter().find(|s| s.id_col == "cn2_dup").unwrap().sv_type,
        "DUP"
    );
    assert_eq!(
        parsed.svs.iter().find(|s| s.id_col == "cn3_dup").unwrap().sv_type,
        "DUP"
    );
    assert_eq!(
        parsed.svs.iter().find(|s| s.id_col == "cn0_del").unwrap().svlen_str,
        "-10000"
    );
    assert_eq!(
        parsed.svs.iter().find(|s| s.id_col == "cn3_dup").unwrap().svlen_str,
        "10000"
    );

    let db = AnnotSvDb::load(&tmp, "GRCh38", "RefSeq", 500, 0.01).unwrap();
    let ann_opts = AnnotateOptions {
        sv_min_size: 50,
        annotation_mode: AnnotationMode::Full,
        re_select1: true,
        re_select2: true,
        sv_input_info: true,
        rank_filter: RankFilter::all(),
        fix_upstream_bugs: false,
    };

    // Library-level annotate_all must reject .tsv.bgz output
    assert!(annotate_all(&db, &parsed, ann_opts, &tmp.join("bad.tsv.bgz")).is_err());

    // Valid .tsv output on 8-column sites-only VCF must have matching header and row column counts
    let out_tsv = tmp.join("sites.annotated.tsv");
    let (full, split) = annotate_all(&db, &parsed, ann_opts, &out_tsv).unwrap();
    assert_eq!((full, split), (4, 0));
    let txt = fs::read_to_string(&out_tsv).unwrap();
    let mut lines = txt.lines();
    let hdr_cols: Vec<&str> = lines.next().unwrap().split('\t').collect();
    assert!(!hdr_cols.contains(&"FORMAT"));
    for row in lines {
        assert_eq!(row.split('\t').count(), hdr_cols.len());
    }

    // 2. Haploid sex-chromosome genotypes (0 = ref, 1 = alt, . = missing) under --fix-upstream-bugs
    let hap_vcf = tmp.join("haploid.vcf");
    fs::write(
        &hap_vcf,
        "##fileformat=VCFv4.2\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tMALE_REF\tMALE_ALT\tMALE_MISS\n\
         chrX\t10000\thap_del\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=15000\tGT\t0\t1\t.\n",
    )
    .unwrap();
    let parsed_hap_inc = parse_vcf(
        &hap_vcf,
        &VcfParseOptions {
            fix_upstream_bugs: true,
            missing_gt_in_samplesid: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(parsed_hap_inc.svs[0].samples_id, "MALE_ALT,MALE_MISS");

    let parsed_hap_exc = parse_vcf(
        &hap_vcf,
        &VcfParseOptions {
            fix_upstream_bugs: true,
            missing_gt_in_samplesid: false,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(parsed_hap_exc.svs[0].samples_id, "MALE_ALT");

    let _ = fs::remove_dir_all(&tmp);
}
