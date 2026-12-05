use std::collections::BTreeSet;

/// Split-level fields needed by AnnotSV-ranking.tcl (Loss & Gain ACMG CNV scoring).
pub struct SplitRankInput<'a> {
    pub gene: &'a str,
    pub hi: &'a str,
    pub morbid: &'a str,
    pub location: &'a str,
    pub location2: &'a str,
    pub cds_len: i64,
    pub cds_pct: i64,
    pub has_p_snvindel: bool,
    pub nb_exons: usize,
    pub frameshift: &'a str,
    pub pli: &'a str,
    pub hi_percent: &'a str,
}

/// Full-level fields needed by AnnotSV-ranking.tcl.
pub struct FullRankInput<'a> {
    pub sv_type_norm: &'a str,
    pub nb_genes: usize,
    pub re_gene: &'a str,
    pub p_loss: bool,
    pub po_p_loss: bool,
    pub b_loss: bool,
    pub po_b_loss_some_g: bool,
    pub po_b_loss_all_g: bool,
    pub p_gain: bool,
    pub po_p_gain: bool,
    pub b_gain: bool,
    pub po_b_gain_some_g: bool,
    pub po_b_gain_all_g: bool,
}

pub struct RankOutput {
    pub score_opt: Option<f64>,
    pub score_str: String,
    pub criteria: String,
    pub acmg_class: &'static str,
}

fn format_tcl_rounded_score(raw: f64) -> (f64, String) {
    // Tcl: double(round(100*$x))/100
    let mut r = (raw * 100.0).round() / 100.0;
    if r == 0.0 {
        r = 0.0; // avoid -0.0
    }
    // Tcl prints floats like 0.0, -0.6, -1.0, -1.6, 0.15, 1.0, 0.9
    let s = if (r.fract()).abs() < 1e-9 {
        format!("{r:.1}")
    } else {
        let two = format!("{r:.2}");
        if two.ends_with('0') {
            two[..two.len() - 1].to_string()
        } else {
            two
        }
    };
    (r, s)
}

fn class_from_score(r: f64) -> &'static str {
    if r >= 0.99 {
        "5"
    } else if r >= 0.9 {
        "4"
    } else if r >= -0.89 {
        "3"
    } else if r >= -0.98 {
        "2"
    } else {
        "1"
    }
}

fn join_sorted_unique(genes: &BTreeSet<String>) -> String {
    let mut out = String::new();
    for (i, g) in genes.iter().enumerate() {
        if i > 0 {
            out.push('/');
        }
        out.push_str(g);
    }
    out
}

/// Exact Tcl comparison semantics for `$pLI >= 0.9` and `$HIpercent <= 10`:
/// Notice in Tcl: `"" >= 0.9` is false ("" < "0.9" lexicographically),
/// whereas `"" <= 10` is TRUE ("" < "10" lexicographically)!
fn tcl_ge_0_9(s: &str) -> bool {
    if s.is_empty() {
        return false;
    }
    if let Ok(v) = s.parse::<f64>() {
        v >= 0.9
    } else {
        s >= "0.9"
    }
}

fn tcl_le_10(s: &str) -> bool {
    if s.is_empty() {
        return true; // matches Tcl string compare "" <= "10"
    }
    if let Ok(v) = s.parse::<f64>() {
        v <= 10.0
    } else {
        s <= "10"
    }
}

fn rank_section1_only(full: &FullRankInput<'_>) -> RankOutput {
    let (score, expl) = if full.re_gene.is_empty() && full.nb_genes == 0 {
        (-0.60, "1B (cf Gene_count, RE_gene, -0.60);".to_string())
    } else {
        (0.0, "1A (cf Gene_count, RE_gene, +0.00);".to_string())
    };
    let (rounded, score_str) = format_tcl_rounded_score(score);
    let acmg_class = class_from_score(rounded);
    RankOutput {
        score_opt: Some(rounded),
        score_str,
        criteria: expl,
        acmg_class,
    }
}

fn rank_loss(full: &FullRankInput<'_>, splits: &[SplitRankInput<'_>], fix_upstream_bugs: bool) -> RankOutput {
    let mut score: f64;
    let mut expl = String::with_capacity(160);

    // Section 1
    if full.re_gene.is_empty() && full.nb_genes == 0 {
        score = -0.60;
        expl.push_str("1B (cf Gene_count, RE_gene, -0.60);");
    } else {
        score = 0.0;
        expl.push_str("1A (cf Gene_count, RE_gene, +0.00);");
    }

    // Section 2 (full flags)
    let has_2a = full.p_loss;
    let has_2b = !full.p_loss && full.po_p_loss;
    let has_2f = !full.p_loss && full.b_loss;
    let has_2g = !full.p_loss && !full.b_loss && full.po_b_loss_some_g;
    let has_4o = full.po_b_loss_all_g && !has_2f;

    // Section 2 (split genes)
    let mut g_2c1 = BTreeSet::new();
    let mut g_2c2 = BTreeSet::new();
    let mut g_2d1 = BTreeSet::new();
    let mut g_2d2 = BTreeSet::new();
    let mut g_2d3 = BTreeSet::new();
    let mut g_2d4 = BTreeSet::new();
    let mut g_2e1 = BTreeSet::new();
    let mut g_2e2 = BTreeSet::new();
    let mut g_2e3 = BTreeSet::new();
    let mut g_2e4 = BTreeSet::new();
    let mut g_2h = BTreeSet::new();

    for sp in splits {
        if sp.hi == "3" || sp.morbid == "yes" {
            let starts_5utr = sp.location2.starts_with("5'UTR");
            let ends_3utr = sp.location2.ends_with("3'UTR");
            if starts_5utr && !ends_3utr {
                if sp.cds_len != 0 {
                    g_2c1.insert(sp.gene.to_string());
                } else {
                    g_2c2.insert(sp.gene.to_string());
                }
            } else if ends_3utr && !starts_5utr {
                let last_ex = format!("exon{}-txEnd", sp.nb_exons);
                let last_in = format!("intron{}-txEnd", sp.nb_exons.saturating_sub(1));
                if sp.cds_len == 0 {
                    g_2d1.insert(sp.gene.to_string());
                } else if sp.location == last_ex && sp.has_p_snvindel {
                    g_2d2.insert(sp.gene.to_string());
                } else if sp.location == last_ex {
                    g_2d3.insert(sp.gene.to_string());
                } else if sp.location != last_ex && sp.location != last_in {
                    g_2d4.insert(sp.gene.to_string());
                }
            } else if !sp.location.contains("txStart") && !sp.location.contains("txEnd") {
                // Exact Tcl exonOverlapped check (lines 283-290 of AnnotSV-ranking.tcl)
                let exon_overlapped = if sp.location.contains("exon") {
                    true
                } else if sp.location.contains("intron") {
                    let stripped = sp.location.replace("intron", "");
                    let bs = stripped.as_bytes();
                    bs.first() != bs.get(2)
                } else {
                    false
                };
                if sp.frameshift == "yes" {
                    g_2e1.insert(sp.gene.to_string());
                } else if exon_overlapped && sp.has_p_snvindel && sp.cds_pct >= 10 {
                    g_2e2.insert(sp.gene.to_string());
                } else if exon_overlapped && sp.has_p_snvindel && sp.cds_pct < 10 {
                    g_2e3.insert(sp.gene.to_string());
                } else if exon_overlapped && !sp.has_p_snvindel && sp.cds_pct > 10 {
                    g_2e4.insert(sp.gene.to_string());
                }
            }
        }

        // 2H evaluation (exact Tcl lines 314-321)
        let mut cnt = 0;
        if tcl_ge_0_9(sp.pli) {
            cnt += 1;
        }
        if tcl_le_10(sp.hi_percent) {
            cnt += 1;
        }
        if cnt >= 2 {
            g_2h.insert(sp.gene.to_string());
        }
    }

    // achieveSVrankingLoss: Section 2 highest score first
    if has_2a {
        score += 1.00;
        expl.push_str("2A (cf P_loss_source, +1.00);");
    } else if !g_2c1.is_empty() {
        score += 0.90;
        expl.push_str(&format!("2C-1 ({}, +0.90);", join_sorted_unique(&g_2c1)));
    } else if !g_2d2.is_empty() {
        score += 0.90;
        expl.push_str(&format!("2D-2 ({}, +0.90);", join_sorted_unique(&g_2d2)));
    } else if !g_2d4.is_empty() {
        score += 0.90;
        expl.push_str(&format!("2D-4 ({}, +0.90);", join_sorted_unique(&g_2d4)));
    } else if !g_2e1.is_empty() {
        score += 0.90;
        expl.push_str(&format!("2E-1 ({}, +0.90);", join_sorted_unique(&g_2e1)));
    } else if !g_2e2.is_empty() {
        score += 0.45;
        expl.push_str(&format!("2E-2 ({}, +0.45);", join_sorted_unique(&g_2e2)));
    } else if !g_2d3.is_empty() {
        score += 0.45;
        expl.push_str(&format!("2D-3 ({}, +0.45);", join_sorted_unique(&g_2d3)));
    } else if !g_2e3.is_empty() {
        score += 0.30;
        expl.push_str(&format!("2E-3 ({}, +0.30);", join_sorted_unique(&g_2e3)));
    } else if !g_2e4.is_empty() {
        score += 0.20;
        expl.push_str(&format!("2E-4 ({}), +0.20;", join_sorted_unique(&g_2e4)));
    } else if !g_2h.is_empty() {
        score += 0.15;
        expl.push_str(&format!("2H ({}, +0.15);", join_sorted_unique(&g_2h)));
    } else if has_2f {
        score += -1.00;
        expl.push_str("2F/4O (cf B_loss_source, -1.00);");
    }

    // Section 2 "0" scores (exact AnnotSV-ranking.tcl lines 410-425)
    let has_2acde = expl.contains("2A")
        || expl.contains("2C")
        || expl.contains("2D")
        || expl.contains("2E");
    if has_2b && !has_2acde {
        if fix_upstream_bugs {
            // Upstream master commit 81f0266 (Issue #341): missing closing parenthesis fixed
            expl.push_str("2B (cf po_P_loss_source, HI, OMIM_morbid, +0.00);");
        } else {
            expl.push_str("2B (cf po_P_loss_source, HI, OMIM_morbid, +0.00;");
        }
    }
    if !g_2c2.is_empty() {
        expl.push_str(&format!("2C-2 ({},+0.00);", join_sorted_unique(&g_2c2)));
    }
    if !g_2d1.is_empty() {
        expl.push_str(&format!("2D-1 ({},+0.00);", join_sorted_unique(&g_2d1)));
    }
    if has_2g {
        expl.push_str("2G (cf po_B_loss_someG_source, +0.00);");
    }

    // Section 3
    if full.nb_genes > 35 {
        score += 0.90;
        expl.push_str(&format!("3C ({} genes, +0.90);", full.nb_genes));
    } else if full.nb_genes > 24 {
        score += 0.45;
        expl.push_str(&format!("3B ({} genes, +0.45);", full.nb_genes));
    } else {
        if full.nb_genes < 2 {
            expl.push_str(&format!("3A ({} gene, +0.00);", full.nb_genes));
        } else {
            expl.push_str(&format!("3A ({} genes, +0.00);", full.nb_genes));
        }
    }

    // Section 4: 4O (note upstream checks 2A, 2F, 2C-1, 2D-2/3/4, 2E-1/2/3/4, and typo `2EH`, NOT `2H`!)
    if has_4o
        && !has_2a
        && !has_2f
        && g_2c1.is_empty()
        && g_2d2.is_empty()
        && g_2d3.is_empty()
        && g_2d4.is_empty()
        && g_2e1.is_empty()
        && g_2e2.is_empty()
        && g_2e3.is_empty()
        && g_2e4.is_empty()
    {
        score += -1.00;
        expl.push_str("4O (cf B_loss_source, po_B_loss_allG_source, -1.00);");
    }

    // Section 5 (without HPO/Exomiser/PhenoGenius -> 5F)
    expl.push_str("5F (+0.00)");

    let (rounded, score_str) = format_tcl_rounded_score(score);
    let acmg_class = class_from_score(rounded);
    RankOutput {
        score_opt: Some(rounded),
        score_str,
        criteria: expl,
        acmg_class,
    }
}

fn rank_gain(full: &FullRankInput<'_>, splits: &[SplitRankInput<'_>]) -> RankOutput {
    let mut score: f64;
    let mut expl = String::with_capacity(160);

    if full.re_gene.is_empty() && full.nb_genes == 0 {
        score = -0.60;
        expl.push_str("1B (cf Gene_count, RE_gene, -0.60);");
    } else {
        score = 0.0;
        expl.push_str("1A (cf Gene_count, RE_gene, +0.00);");
    }

    let has_2a = full.p_gain;
    let has_2b = !full.p_gain && full.po_p_gain;
    let has_2c = !full.p_gain && full.po_b_gain_all_g;
    let has_2de = !full.p_gain && !full.po_b_gain_all_g && full.b_gain;
    let has_2g = !full.p_gain && !full.po_b_gain_all_g && !full.b_gain && full.po_b_gain_some_g;
    let has_4o = full.po_b_gain_all_g || full.b_gain || full.po_b_gain_some_g;

    let mut has_2d = false;
    let mut has_2e = false;
    let mut g_2i1 = BTreeSet::new();
    let mut g_2i3 = BTreeSet::new();
    let mut g_2j = BTreeSet::new();
    let mut g_2h2 = BTreeSet::new();
    let mut g_2l = BTreeSet::new();

    for sp in splits {
        if has_2de {
            if !sp.location.contains("exon") && !sp.location.contains("intron") {
                has_2d = true;
            } else {
                has_2e = true;
            }
        }
        let s_tx = sp.location.starts_with("txStart");
        let e_tx = sp.location.ends_with("txEnd");
        if sp.hi == "3" || sp.morbid == "yes" {
            if !s_tx && !e_tx {
                if sp.frameshift == "yes" {
                    g_2i1.insert(sp.gene.to_string());
                } else {
                    g_2i3.insert(sp.gene.to_string());
                }
            } else if !s_tx || !e_tx {
                g_2j.insert(sp.gene.to_string());
            } else if sp.location == "txStart-txEnd" {
                g_2h2.insert(sp.gene.to_string());
            }
        } else if !s_tx || !e_tx {
            g_2l.insert(sp.gene.to_string());
        }
    }

    if has_2a {
        score += 1.00;
        expl.push_str("2A (cf P_gain_source, +1.00);");
    } else if !g_2i1.is_empty() {
        score += 0.45;
        expl.push_str(&format!("2I-1 ({}, +0.45);", join_sorted_unique(&g_2i1)));
    } else if has_2c {
        score += -1.00;
        expl.push_str("2C (cf po_B_gain_allG_source, -1.00);");
    } else if has_2d {
        score += -1.00;
        expl.push_str("2D (cf B_gain_source, -1.00);");
    }

    if has_2b {
        expl.push_str("2B (cf po_P_gain_source, TS, OMIM_morbid, +0.00);");
    }
    if has_2e {
        expl.push_str("2E (cf B_gain_source, +0.00);");
    }
    if has_2g {
        expl.push_str("2G (cf po_B_gain_someG_source, +0.00);");
    }
    if !g_2h2.is_empty() {
        expl.push_str(&format!("2H-2 ({}, +0.00);", join_sorted_unique(&g_2h2)));
    }
    if !g_2i3.is_empty() {
        expl.push_str(&format!("2I-3 ({}, +0.00);", join_sorted_unique(&g_2i3)));
    }
    if !g_2j.is_empty() {
        expl.push_str(&format!("2J ({}, +0.00);", join_sorted_unique(&g_2j)));
    }
    if !g_2l.is_empty() {
        expl.push_str(&format!("2L ({}, +0.00);", join_sorted_unique(&g_2l)));
    }

    if full.nb_genes > 49 {
        score += 0.90;
        expl.push_str(&format!("3C ({} genes, +0.90);", full.nb_genes));
    } else if full.nb_genes > 34 {
        score += 0.45;
        expl.push_str(&format!("3B ({} genes, +0.45);", full.nb_genes));
    } else if full.nb_genes < 2 {
        expl.push_str(&format!("3A ({} gene, +0.00);", full.nb_genes));
    } else {
        expl.push_str(&format!("3A ({} genes, +0.00);", full.nb_genes));
    }

    if has_4o {
        expl.push_str("4O (cf po_B_gain_AllG_source, B_gain_source, po_B_gain_SomeG_source, +0.00);");
    }
    expl.push_str("5F (+0.00)");

    let (rounded, score_str) = format_tcl_rounded_score(score);
    let acmg_class = class_from_score(rounded);
    RankOutput {
        score_opt: Some(rounded),
        score_str,
        criteria: expl,
        acmg_class,
    }
}

pub fn rank_sv(full: &FullRankInput<'_>, splits: &[SplitRankInput<'_>]) -> RankOutput {
    rank_sv_with_opts(full, splits, false, false)
}

pub fn rank_sv_with_opts(
    full: &FullRankInput<'_>,
    splits: &[SplitRankInput<'_>],
    fix_upstream_bugs: bool,
    section1_only: bool,
) -> RankOutput {
    match full.sv_type_norm {
        "DEL" => {
            if section1_only {
                rank_section1_only(full)
            } else {
                rank_loss(full, splits, fix_upstream_bugs)
            }
        }
        "DUP" => {
            if section1_only {
                rank_section1_only(full)
            } else {
                rank_gain(full, splits)
            }
        }
        _ => RankOutput {
            score_opt: None,
            score_str: String::new(),
            criteria: String::new(),
            acmg_class: "NA",
        },
    }
}
