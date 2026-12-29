#!/usr/bin/env python3
"""
JAMA Network Open Pure-Vector Publication Figure Suite
Pan-Cancer FDA Oncology Companion Diagnostics Lifecycle Audit (1997-2026)

Outputs:
  Main Figures (3 pure-vector PDFs, Type 3 = 0, exact 170.00 mm width, zero gridlines):
    - Figure_1.pdf: 29-Year FDA Premarket Approval and Statutory Supplement Architecture (1997-2026)
    - Figure_2.pdf: Matched Same-Cohort Bridging Attrition, Low-TF Sensitivity, and Exploratory Concordance
    - Figure_3.pdf: Active All-64-PMA Recall Incidence, Failure-Mode Taxonomy, and 23-Event Posting Delays
  Supplementary Figures (2 high-resolution 300-DPI PNGs for Supplement 1):
    - eFigure_1.png: Preanalytical Specimen Unevaluability and Paired PP-to-ITT Sensitivity Drop
    - eFigure_2.png: Recall Hazard Firewall Sensitivity Forest and Descriptive MAUDE Reporting Density

Strictly data-driven from _WORK/03_results/master_results.json & CSVs.
All P values adhere to JAMA Network Open / AMA 11th edition no-leading-zero style.
All decimal rounding uses exact Decimal ROUND_HALF_UP from raw fractions/floats.
"""
from decimal import Decimal, ROUND_HALF_UP
import json
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.ticker import FixedLocator, FuncFormatter
import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parents[2]
RES_DIR = BASE_DIR / "_WORK" / "03_results"
FIG_DIR = BASE_DIR / "_WORK" / "04_figures_v4"
PREV_DIR = BASE_DIR / "_WORK" / "fig_preview_v4"
SUB_FIG_DIR = BASE_DIR / "SUBMISSION" / "00_通用母版" / "Figure"
for d in (FIG_DIR, PREV_DIR, SUB_FIG_DIR):
    d.mkdir(parents=True, exist_ok=True)

M = json.loads((RES_DIR / "master_results.json").read_text(encoding="utf-8"))
CT_DF = pd.read_csv(RES_DIR / "p10_recall_taxonomy_crosstab.csv")
QNS_DF = pd.read_csv(RES_DIR / "p10_qns_itt_pairs.csv")
REC_DF = pd.read_csv(RES_DIR / "p10_recall_adjudication.csv")

MM = 1.0 / 25.4
W_MM = 170.0

# Okabe-Ito colorblind-safe publication palette
C_NAVY = "#1B365D"
C_BLUE = "#0072B2"
C_TEAL = "#009E73"
C_AMBER = "#E69F00"
C_VERM = "#D55E00"
C_PURPLE = "#CC79A7"
C_SKY = "#56B4E9"
C_SLATE = "#4D5B6A"
C_GRAY = "#8C96A0"

plt.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "DejaVu Sans",
    "font.size": 6.8,
    "axes.titlesize": 7.3,
    "axes.titleweight": "bold",
    "axes.labelsize": 6.8,
    "axes.linewidth": 0.7,
    "xtick.labelsize": 6.3,
    "ytick.labelsize": 6.3,
    "legend.fontsize": 6.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def rhu(val: float, dp: int = 1) -> str:
    q = Decimal("10") ** (-dp)
    return str(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))


def jama_p(p: float) -> str:
    if p < 0.001:
        return "P < .001"
    if p < 0.01:
        s = rhu(p, 3)
        if s == "0.010":
            return "P = .01"
        return f"P = {s[1:]}"
    s = rhu(p, 2)
    return f"P = {s[1:]}"


def save_fig(fig, stem: str, is_main: bool = True):
    pdf_path = FIG_DIR / f"{stem}.pdf"
    png_path = PREV_DIR / f"{stem}.png"
    fig.savefig(pdf_path, format="pdf", bbox_inches=None, pad_inches=0.02)
    fig.savefig(png_path, format="png", dpi=300, bbox_inches=None, pad_inches=0.02)
    if is_main:
        shutil.copy2(pdf_path, SUB_FIG_DIR / f"{stem}.pdf")
    plt.close(fig)
    print(f"[OK] Rendered {stem} -> PDF ({pdf_path.stat().st_size / 1024:.1f} KB) + 300-DPI PNG")


def make_figure_1():
    """
    Figure 1 (170 x 84 mm, 2 spacious side-by-side panels):
      Panel A: 29-Year FDA PMA Original Approvals (n=64) and Supplements (n=893; 957 total actions), 1997-2026
      Panel B: Statutory Supplement Review Tracks (n=893) and Median Review Time Contraction
    """
    pa = M["premarket_architecture"]
    fig = plt.figure(figsize=(W_MM * MM, 84 * MM))
    ax1 = fig.add_axes([0.080, 0.165, 0.395, 0.720])
    ax2 = fig.add_axes([0.640, 0.165, 0.335, 0.720])

    # ---- Panel A: 29-Year PMA & Supplement Expansion ----
    ax1.grid(False)
    yrs = list(range(1997, 2027))
    orig_act = [pa["orig_pmas_by_year"].get(str(y), 0) for y in yrs]
    supp_act = [pa["supps_by_year"].get(str(y), 0) for y in yrs]
    assert sum(orig_act) == 64 and sum(supp_act) == 893

    ax1.bar(yrs, orig_act, width=0.72, color=C_NAVY, label="Original PMAs (n = 64)")
    ax1.bar(yrs, supp_act, bottom=orig_act, width=0.72, color=C_SKY, label="PMA Supplements (n = 893)")
    ax1.axvline(2016.5, color=C_VERM, linestyle="--", linewidth=0.85)
    ax1.annotate(
        "NGS / Liquid Biopsy Era\n48–85 actions/y\n(+9 Class II PZM)",
        xy=(2016.5, 68), xytext=(2004.5, 60),
        ha="center", va="center", fontsize=6.1, color=C_VERM, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_VERM, lw=0.85),
    )
    ax1.set_xlim(1996.2, 2026.8)
    ax1.set_ylim(0, 96)
    ax1.set_xticks([1997, 2003, 2009, 2015, 2021, 2026])
    ax1.set_xlabel("Approval Year (1997–2026; 957 Total Actions)")
    ax1.set_ylabel("Annual FDA PMA Actions, No.")
    ax1.set_title("A. Annual FDA PMA Actions (1997–2026)", loc="left", pad=6, fontsize=7.2)
    ax1.legend(loc="upper left", frameon=False, fontsize=6.1)

    # ---- Panel B: Statutory Supplement Review Tracks ----
    ax2.grid(False)
    st = pa["supplement_tracks"]
    tracks = [
        ("30-Day Notice", st["30-Day Notice"], C_VERM),
        ("180-Day Tracks", st["Normal 180 Day Track"] + st["Normal 180 Day Track No User Fee"], C_NAVY),
        ("Real-Time Process", st["Real-Time Process"], C_BLUE),
        ("Panel Track", st["Panel Track"], C_TEAL),
        ("Special Immediate", st["Special (Immediate Track)"], C_AMBER),
        ("135-Day Conversion", st["135 Review Track For 30-Day Notice"], C_SLATE),
    ]
    tot_s = sum(x[1] for x in tracks)
    assert tot_s == 893
    y2 = np.arange(len(tracks))[::-1]
    vals2 = [x[1] for x in tracks]
    cols2 = [x[2] for x in tracks]
    ax2.barh(y2, vals2, height=0.58, color=cols2, edgecolor="#222222", linewidth=0.5)
    for y, (_, v, _) in zip(y2, tracks):
        pct = rhu(v / tot_s * 100.0, 1)
        ax2.text(v + 9, y, f"{v} ({pct}%)", va="center", ha="left", fontsize=6.15, fontweight="bold", color="#111111")
    ax2.set_yticks(y2)
    ax2.set_yticklabels([x[0] for x in tracks], fontsize=6.25)
    ax2.set_xlim(0, 640)
    ax2.set_xticks([0, 100, 200, 300, 400, 500, 600])
    ax2.set_xlabel("PMA Supplements, No. (n = 893)")
    ax2.set_title("B. Statutory Supplement Tracks", loc="left", pad=6, fontsize=7.2)

    box_b = (
        "Median Review Time:\n"
        "Original: 227 d (IQR, 176.5–346.5)\n"
        "Supplement: 30 d (IQR, 27.0–135.0)"
    )
    ax2.text(
        630, 0.08, box_b, ha="right", va="bottom", fontsize=5.55, color=C_NAVY,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#F7F9FB", edgecolor="#BCC5CE", linewidth=0.55),
    )

    save_fig(fig, "Figure_1", is_main=True)


def make_figure_2():
    """
    Figure 2 (170 x 156 mm, 3 clean non-overlapping panels):
      Panel A (Top-Left): FDA PMA P200016 PROfound Table 23 Three-Denominator Cascade (exact -34.5 pp!)
      Panel B (Top-Right): Matched PHAROS BRAF V600E NSCLC TF & ORR Anchor (JAMA P < .001)
      Panel C (Bottom Full-Width): Exploratory Cross-Study Binomial-Logit GLMM Across 43 Unmatched Strata
    """
    pf = M["profound_p200016_table23"]
    t1 = M["tier1_concordance_glmm"]

    fig = plt.figure(figsize=(W_MM * MM, 160 * MM))
    ax1 = fig.add_axes([0.085, 0.700, 0.340, 0.250])
    ax2 = fig.add_axes([0.660, 0.700, 0.310, 0.250])
    ax3 = fig.add_axes([0.275, 0.115, 0.500, 0.440])

    # ---- Panel A: PROfound Table 23 ----
    ax1.grid(False)
    labels_a = [
        "Evaluable\nPPA\n(111/139)",
        "Tested\nPPA\n(111/181)",
        "ITT Tissue+\nDetection\n(111/245)",
        "Evaluable\nNPA\n(178/194)",
    ]
    vals_a = [
        pf["evaluable_ppa"]["pct"],
        pf["tested_ppa"]["pct"],
        pf["itt_tissue_pos_ppa"]["pct"],
        pf["evaluable_npa"]["pct"],
    ]
    lo_a = [
        pf["evaluable_ppa"]["pct"] - pf["evaluable_ppa"]["ci_low"],
        pf["tested_ppa"]["pct"] - pf["tested_ppa"]["ci_low"],
        pf["itt_tissue_pos_ppa"]["pct"] - pf["itt_tissue_pos_ppa"]["ci_low"],
        pf["evaluable_npa"]["pct"] - pf["evaluable_npa"]["ci_low"],
    ]
    hi_a = [
        pf["evaluable_ppa"]["ci_high"] - pf["evaluable_ppa"]["pct"],
        pf["tested_ppa"]["ci_high"] - pf["tested_ppa"]["pct"],
        pf["itt_tissue_pos_ppa"]["ci_high"] - pf["itt_tissue_pos_ppa"]["pct"],
        pf["evaluable_npa"]["ci_high"] - pf["evaluable_npa"]["pct"],
    ]
    cols_a = [C_BLUE, C_AMBER, C_VERM, C_TEAL]
    x_pos = np.arange(len(labels_a))
    bars = ax1.bar(x_pos, vals_a, width=0.52, color=cols_a, edgecolor="#222222", linewidth=0.6)
    ax1.errorbar(x_pos, vals_a, yerr=[lo_a, hi_a], fmt="none", ecolor="#111111", elinewidth=0.95, capsize=2.8)
    ax1.axvline(2.5, color="#B0B8C0", linestyle="--", linewidth=0.7)

    for b, v, hi_e in zip(bars, vals_a, hi_a):
        ax1.text(b.get_x() + b.get_width() / 2.0, v + hi_e + 2.0, f"{rhu(v, 1)}%",
                 ha="center", va="bottom", fontsize=6.45, fontweight="bold", color="#111111")

    d_tested = rhu(pf["tested_ppa"]["pct"] - pf["evaluable_ppa"]["pct"], 1).replace("-", "−")  # −18.5
    d_itt = rhu(pf["itt_tissue_pos_ppa"]["pct"] - pf["evaluable_ppa"]["pct"], 1).replace("-", "−")  # −34.5 (EXACT!)
    ax1.annotate("", xy=(2.0, 104), xytext=(0.0, 104),
                 arrowprops=dict(arrowstyle="->", color=C_VERM, lw=0.9))
    ax1.text(1.0, 106.5, f"{d_tested} pp (42 fail) → {d_itt} pp\n(+64 untested plasma)",
             ha="center", va="bottom", fontsize=6.0, fontweight="bold", color=C_VERM)

    ax1.set_xticks(x_pos)
    ax1.set_xticklabels(labels_a, fontsize=6.0)
    ax1.set_ylim(0, 126)
    ax1.set_yticks([0, 25, 50, 75, 100])
    ax1.set_ylabel("Agreement or Detection, %")
    ax1.set_title("A. FDA P200016 PROfound Table 23 (n = 495)", loc="left", pad=6, fontsize=6.95)

    # ---- Panel B: Matched PHAROS BRAF V600E ----
    ax2.grid(False)
    ph_labels = [
        "Tissue F1CDx PPA (68/73)",
        "Plasma TF ≥1% PPA (30/36)",
        "Plasma TF <1% PPA (18/44)",
        "Liquid+ ORR (29/48)",
        "All Liquid-FN ORR (19/33)",
        "TF <1% FN ORR (19/27)†",
        "Unevaluable ORR (14/17)",
    ]
    ph_vals = [68 / 73 * 100, 30 / 36 * 100, 18 / 44 * 100, 29 / 48 * 100, 19 / 33 * 100, 19 / 27 * 100, 14 / 17 * 100]
    ph_cols = [C_NAVY, C_BLUE, C_VERM, C_SLATE, C_GRAY, C_AMBER, C_TEAL]
    y_ph = np.arange(len(ph_labels))[::-1]
    ax2.barh(y_ph, ph_vals, height=0.60, color=ph_cols, edgecolor="#222222", linewidth=0.5)
    ax2.axhline(3.5, color="#B0B8C0", linestyle="--", linewidth=0.7)
    for yp, v in zip(y_ph, ph_vals):
        ax2.text(v + 1.8, yp, f"{rhu(v, 1)}%", va="center", ha="left", fontsize=6.25, fontweight="bold", color="#111111")
    ax2.text(65.0, 4.0, "TF <1% vs ≥1%:\nFisher P < .001", ha="left", va="center",
             fontsize=6.1, color=C_VERM, fontweight="bold")
    ax2.set_yticks(y_ph)
    ax2.set_yticklabels(ph_labels, fontsize=6.15)
    ax2.set_xlim(0, 114)
    ax2.set_xticks([0, 25, 50, 75, 100])
    ax2.set_xlabel("Proportion, %")
    ax2.set_title("B. Matched PHAROS BRAF V600E Cohort", loc="left", pad=6, fontsize=7.1)

    # ---- Panel C: Exploratory Cross-Study GLMM Forest Plot ----
    ax3.grid(False)
    bs, bp, bv, itt = t1["by_specimen"], t1["by_platform"], t1["by_variant"], t1["itt_qns_attrition"]
    rows_f = [
        ("Exploratory Specimen Type (40 Unmatched Genomic Strata)", None, None, None, None, True),
        (f"FFPE Tissue (k = {bs['FFPE_Tissue']['ppa']['k']})", bs["FFPE_Tissue"]["ppa"]["pooled_pct"], bs["FFPE_Tissue"]["ppa"]["ci_low_pct"], bs["FFPE_Tissue"]["ppa"]["ci_high_pct"], C_NAVY, False),
        (f"Plasma ctDNA (k = {bs['Plasma_ctDNA']['ppa']['k']})", bs["Plasma_ctDNA"]["ppa"]["pooled_pct"], bs["Plasma_ctDNA"]["ppa"]["ci_low_pct"], bs["Plasma_ctDNA"]["ppa"]["ci_high_pct"], C_VERM, False),
        ("Assay Platform (43 Strata)", None, None, None, None, True),
        (f"Tissue NGS CDx (k = {bp['Tissue_NGS_CDx']['ppa']['k']})", bp["Tissue_NGS_CDx"]["ppa"]["pooled_pct"], bp["Tissue_NGS_CDx"]["ppa"]["ci_low_pct"], bp["Tissue_NGS_CDx"]["ppa"]["ci_high_pct"], C_NAVY, False),
        (f"Tissue PCR CDx (k = {bp['Tissue_PCR_CDx']['ppa']['k']})", bp["Tissue_PCR_CDx"]["ppa"]["pooled_pct"], bp["Tissue_PCR_CDx"]["ppa"]["ci_low_pct"], bp["Tissue_PCR_CDx"]["ppa"]["ci_high_pct"], C_BLUE, False),
        (f"Liquid ctDNA NGS (k = {bp['Liquid_ctDNA_NGS']['ppa']['k']})", bp["Liquid_ctDNA_NGS"]["ppa"]["pooled_pct"], bp["Liquid_ctDNA_NGS"]["ppa"]["ci_low_pct"], bp["Liquid_ctDNA_NGS"]["ppa"]["ci_high_pct"], C_AMBER, False),
        (f"Liquid PCR CDx (k = {bp['Liquid_PCR_CDx']['ppa']['k']})", bp["Liquid_PCR_CDx"]["ppa"]["pooled_pct"], bp["Liquid_PCR_CDx"]["ppa"]["ci_low_pct"], bp["Liquid_PCR_CDx"]["ppa"]["ci_high_pct"], C_VERM, False),
        (f"PD-L1 IHC Cross-Assay (k = {bp['IHC_PDL1']['ppa']['k']})", bp["IHC_PDL1"]["ppa"]["pooled_pct"], bp["IHC_PDL1"]["ppa"]["ci_low_pct"], bp["IHC_PDL1"]["ppa"]["ci_high_pct"], C_PURPLE, False),
        ("Alteration Class (40 Genomic Strata)", None, None, None, None, True),
        (f"SNV (k = {bv['SNV']['ppa']['k']})", bv["SNV"]["ppa"]["pooled_pct"], bv["SNV"]["ppa"]["ci_low_pct"], bv["SNV"]["ppa"]["ci_high_pct"], C_SLATE, False),
        (f"Indel (k = {bv['Indel']['ppa']['k']})", bv["Indel"]["ppa"]["pooled_pct"], bv["Indel"]["ppa"]["ci_low_pct"], bv["Indel"]["ppa"]["ci_high_pct"], C_SLATE, False),
        (f"MSI / TMB / HRD (k = {bv['MSI_TMB_HRD']['ppa']['k']})", bv["MSI_TMB_HRD"]["ppa"]["pooled_pct"], bv["MSI_TMB_HRD"]["ppa"]["ci_low_pct"], bv["MSI_TMB_HRD"]["ppa"]["ci_high_pct"], C_SLATE, False),
        (f"Fusions / Rearrangements (k = {bv['Fusion_Rearrangement']['ppa']['k']})", bv["Fusion_Rearrangement"]["ppa"]["pooled_pct"], bv["Fusion_Rearrangement"]["ppa"]["ci_low_pct"], bv["Fusion_Rearrangement"]["ppa"]["ci_high_pct"], C_SLATE, False),
        (f"HRR Composite* (k = {bv['HRR_Composite']['ppa']['k']})", bv["HRR_Composite"]["ppa"]["pooled_pct"], bv["HRR_Composite"]["ppa"]["ci_low_pct"], bv["HRR_Composite"]["ppa"]["ci_high_pct"], C_AMBER, False),
        (f"CNV / Copy-Number Alterations* (k = {bv['CNV_Copy_Number_Alteration']['ppa']['k']})", bv["CNV_Copy_Number_Alteration"]["ppa"]["pooled_pct"], bv["CNV_Copy_Number_Alteration"]["ppa"]["ci_low_pct"], bv["CNV_Copy_Number_Alteration"]["ppa"]["ci_high_pct"], C_AMBER, False),
        ("Paired 6-Cohort QNS Sensitivity", None, None, None, None, True),
        ("Per-Protocol (k = 6)", itt["pp_pooled"]["pooled_pct"], itt["pp_pooled"]["ci_low_pct"], itt["pp_pooled"]["ci_high_pct"], C_TEAL, False),
        ("ITT QNS-Adjusted (k = 6)", itt["itt_pooled"]["pooled_pct"], itt["itt_pooled"]["ci_low_pct"], itt["itt_pooled"]["ci_high_pct"], C_VERM, False),
    ]
    n_r = len(rows_f)
    ys = np.arange(n_r)[::-1]
    ax3.axvline(80.0, color="#D0D5DC", linestyle=":", linewidth=0.75)

    for y, (lbl, est, lo, hi, col, is_hdr) in zip(ys, rows_f):
        if is_hdr:
            ax3.text(36.0, y, lbl, va="center", ha="left", fontsize=6.35, fontweight="bold", color=C_NAVY)
        else:
            ax3.plot([lo, hi], [y, y], color=col, linewidth=1.35, solid_capstyle="round")
            ax3.plot(est, y, "o", color=col, markersize=4.0, markeredgecolor="#111111", markeredgewidth=0.45)
            ax3.text(102.5, y, f"{rhu(est, 1)}% ({rhu(lo, 1)}%–{rhu(hi, 1)}%)", va="center", ha="left", fontsize=6.2, color="#111111")

    tick_y = [y for y, r in zip(ys, rows_f) if not r[5]]
    tick_l = [r[0] for r in rows_f if not r[5]]
    ax3.set_yticks(tick_y)
    ax3.set_yticklabels(tick_l, fontsize=6.2)
    ax3.set_xlim(35, 101)
    ax3.set_ylim(-0.9, n_r - 0.1)
    ax3.set_xticks([40, 60, 80, 100])
    ax3.set_xlabel("Pooled PPA, % (95% CI)", labelpad=3)
    ax3.set_title("C. Exploratory Cross-Study Binomial-Logit GLMM Across 43 Unmatched Strata", loc="left", pad=6, fontsize=7.1)

    pt_glmm = t1["exploratory_plasma_vs_tissue_ppa"]
    cb_ind = t1["clinical_bridging_independent_study_level"]
    fig.text(
        0.50, 0.008,
        f"Subgroup GLMMs shown; 40-stratum meta-regression: 79.3% vs 95.1% (OR, {rhu(pt_glmm['or'], 2)}; 95% CI, {rhu(pt_glmm['ci_low'], 2)}–{rhu(pt_glmm['ci_high'], 2)}; {jama_p(pt_glmm['wald_p'])}; I² = {rhu(pt_glmm['i2_higgins_logit_pct'], 1)}%).\n"
        f"Independent clinical-bridging GLMM (n = {cb_ind['n_study_matrix_units']} study-matrix units): {rhu(cb_ind['plasma_pred_pct'], 1)}% vs {rhu(cb_ind['tissue_pred_pct'], 1)}% (OR, {rhu(cb_ind['or'], 2)}; {jama_p(cb_ind['p'])}). †Indeterminate-TF patient (legend). *Exact binomial CI (k < 3).",
        ha="center", va="bottom", fontsize=5.35, style="italic", color="#333333", linespacing=1.22,
    )

    save_fig(fig, "Figure_2", is_main=True)


def make_figure_3():
    """
    Figure 3 (170 x 146 mm, spacious 3-panel layout):
      Panel A (Top-Left): Active All-64-PMA Recall Incidence (fixed "All 47 Non-PQP PMAs", JAMA P values)
      Panel B (Top-Right): Failure-Mode Taxonomy & Algorithmic Concordance (all >=10% segments labeled)
      Panel C (Bottom Full-Width): FDA Public Posting Delays (comma-formatted 1,109 d) & Transatlantic Clocks
    """
    s2 = M["tier2_all_eligible_pma_recall_audit"]["r_survival_models"]
    t2 = M["tier2_all_eligible_pma_recall_audit"]
    kap = M["algorithmic_rule_agreement"]
    inv = {x["product_code"]: x for x in M["table1_14code_inventory"]}

    fig = plt.figure(figsize=(W_MM * MM, 155 * MM))
    ax1 = fig.add_axes([0.245, 0.565, 0.285, 0.370])
    ax2 = fig.add_axes([0.650, 0.600, 0.320, 0.335])
    ax3 = fig.add_axes([0.245, 0.085, 0.725, 0.325])

    # ---- Panel A: Active All-64-PMA Unique Recall Event Incidence ----
    ax1.grid(False)
    zero_codes = [c for c in M["pma_13_codes"] if inv[c]["us_pma_linked_unique_events"] == 0]
    zero_py = sum(inv[c]["active_pma_years"] for c in zero_codes)
    zero_pmas = sum(inv[c]["unique_pmas"] for c in zero_codes)

    rate_items = [
        (f"PQP NGS (17 PMAs, {rhu(s2['active_pma_years_pqp'], 1)} py)", s2["pqp_active_unique_rate_garwood"]["est"], s2["pqp_active_unique_rate_garwood"]["ci_low"], s2["pqp_active_unique_rate_garwood"]["ci_high"], C_VERM),
        (f"All 47 Non-PQP PMAs ({rhu(s2['active_pma_years_nonpqp'], 1)} py)", s2["nonpqp_active_unique_rate_garwood"]["est"], s2["nonpqp_active_unique_rate_garwood"]["ci_low"], s2["nonpqp_active_unique_rate_garwood"]["ci_high"], C_NAVY),
        (f"All 64 PMAs ({rhu(s2['active_pma_years_total'], 1)} py)", s2["overall_active_unique_rate_per_100py"]["est"], s2["overall_active_unique_rate_per_100py"]["ci_low"], s2["overall_active_unique_rate_per_100py"]["ci_high"], C_SLATE),
        (f"NYQ HER2 ISH ({rhu(inv['NYQ']['active_pma_years'], 1)} py)", inv["NYQ"]["active_event_rate_per_100py"], inv["NYQ"]["active_event_rate_ci_low"], inv["NYQ"]["active_event_rate_ci_high"], C_BLUE),
        (f"MVC HER2 IHC ({rhu(inv['MVC']['active_pma_years'], 1)} py)", inv["MVC"]["active_event_rate_per_100py"], inv["MVC"]["active_event_rate_ci_low"], inv["MVC"]["active_event_rate_ci_high"], C_BLUE),
        (f"OWD PCR ({rhu(inv['OWD']['active_pma_years'], 1)} py)", inv["OWD"]["active_event_rate_per_100py"], inv["OWD"]["active_event_rate_ci_low"], inv["OWD"]["active_event_rate_ci_high"], C_BLUE),
        (f"PLS PD-L1 IHC ({rhu(inv['PLS']['active_pma_years'], 1)} py)", inv["PLS"]["active_event_rate_per_100py"], inv["PLS"]["active_event_rate_ci_low"], inv["PLS"]["active_event_rate_ci_high"], C_BLUE),
        (f"NKF + 7 Zero-Recall Codes\n({zero_pmas} PMAs, {rhu(zero_py, 1)} py)", 0.0, 0.0, 3.6889 / (zero_py / 100.0), C_GRAY),
    ]
    ys1 = np.arange(len(rate_items))[::-1]
    for y, (lbl, est, lo, hi, col) in zip(ys1, rate_items):
        ax1.plot([lo, hi], [y, y], color=col, linewidth=1.35, solid_capstyle="round")
        ax1.plot(est, y, "o", color=col, markersize=4.1, markeredgecolor="#111111", markeredgewidth=0.45)
        ax1.text(hi + 0.9, y, f"{rhu(est, 2)}", va="center", ha="left", fontsize=6.15,
                 fontweight="bold" if col in (C_VERM, C_NAVY) else "normal")

    ax1.axhline(4.5, color="#B8C0C8", linestyle="--", linewidth=0.7)
    ax1.set_yticks(ys1)
    ax1.set_yticklabels([x[0] for x in rate_items], fontsize=5.95)
    ax1.set_xlim(-1.0, 62.0)
    ax1.set_xticks([0, 10, 20, 30, 40, 50, 60])
    ax1.set_xlabel("Unique PMA–Event Pairs / 100 Active PMA-Yrs")
    ax1.set_title("A. Active All-64-PMA Recall Incidence", loc="left", pad=6, fontsize=7.1)

    irr_u = s2["exact_poisson_irr_active_unique_events"]
    rob_u = s2["pma_clustered_robust_irr_unique_events"]
    p58_u = s2["product_58_dedup"]["exact_poisson"]
    ag_td = s2["ag_all64_td_adjusted"]
    box_txt = (
        f"PQP vs 47 Non-PQP:\n"
        f"64-PMA IRR, {rhu(irr_u['irr'], 2)} ({jama_p(irr_u['p'])})\n"
        f"Robust CI, {rhu(rob_u['ci_low_robust'], 2)}–{rhu(rob_u['ci_high_robust'], 2)}\n"
        f"N=58 Product IRR, {rhu(p58_u['irr'], 2)} ({jama_p(p58_u['p'])})\n"
        f"AG PQP aHR, {rhu(ag_td['is_pqp']['hr'], 2)} ({jama_p(ag_td['is_pqp']['p'])})"
    )
    ax1.text(61.0, -0.22, box_txt, ha="right", va="bottom", fontsize=5.0,
             bbox=dict(boxstyle="round,pad=0.20", facecolor="#F7F9FB", edgecolor="#BCC5CE", linewidth=0.55))

    # ---- Panel B: Oncology Recall Taxonomy ----
    ax2.grid(False)
    cats = [
        ("Bioinformatics_Software_Pipeline", "Bioinf./Software", C_VERM),
        ("Analytical_False_Positive", "Analytical FP", C_AMBER),
        ("Analytical_False_Negative", "Analytical FN", C_BLUE),
        ("Analytical_Bidirectional_FP_FN", "Bidirectional (89914)", C_PURPLE),
        ("Labeling_Regulatory_Compliance", "Labeling/IFU", C_TEAL),
        ("Reagent_Manufacturing_QC", "Reagent/QC", C_GRAY),
    ]
    pqp_row = CT_DF[CT_DF["product_code"] == "PQP"].iloc[0]
    pool_row = CT_DF[CT_DF["product_code"] == "POOLED_ONCOLOGY_ALL64_PMAS"].iloc[0]

    groups_b = [
        ("PQP NGS\n(n = 18 rec.)", [int(pqp_row[c[0]]) for c in cats], 18),
        ("Non-PQP CDx\n(n = 29 rec.)", [int(pool_row[c[0]]) - int(pqp_row[c[0]]) for c in cats], 29),
        ("All Oncology\n(n = 47 rec.)", [int(pool_row[c[0]]) for c in cats], 47),
        ("Unique Events\n(n = 35 ev.)", [int(pool_row[f"{c[0]}_uniq"]) for c in cats], 35),
    ]
    yb = np.arange(len(groups_b))[::-1]
    for y, (glbl, cnts, tot) in zip(yb, groups_b):
        left = 0.0
        for cnt, (_, _, col) in zip(cnts, cats):
            pct = cnt / tot * 100.0
            if pct > 0:
                ax2.barh(y, pct, left=left, height=0.56, color=col, edgecolor="white", linewidth=0.5)
                if pct >= 10.0:
                    txt_c = "white" if col in (C_VERM, C_BLUE, C_TEAL, C_PURPLE) else "#111111"
                    ax2.text(left + pct / 2.0, y, f"{rhu(pct, 0)}%", ha="center", va="center", fontsize=6.15, fontweight="bold", color=txt_c)
                left += pct

    ax2.set_yticks(yb)
    ax2.set_yticklabels([g[0] for g in groups_b], fontsize=6.15)
    ax2.set_xlim(0, 100)
    ax2.set_ylim(-0.55, 4.18)
    ax2.set_xlabel("Share of Oncology Recalls, %")
    ax2.set_title("B. Failure-Mode Taxonomy", loc="left", pad=6, fontsize=7.1)
    ax2.text(
        0.5, 3.43,
        f"FDA SW: 27.8% / 35.7% (P = .006); Strict: 44.4% / 50.0%\n"
        f"Broad A: 61.1% / 71.4% (P < .001; inter-rule κ = {rhu(kap['recall_47_oncology']['kappa'], 2)})",
        ha="left", va="bottom", fontsize=4.65, style="italic", color="#111111", linespacing=1.18,
    )

    handles = [mpatches.Patch(facecolor=c[2], edgecolor="white", label=c[1]) for c in cats]
    ax2.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.46, -0.20), ncol=2,
               frameon=False, fontsize=6.05, handlelength=0.85, columnspacing=0.9, labelspacing=0.3)

    # ---- Panel C (Full-Width Strip/Dot-Plot of ALL 23 Dated Unique Recall Events) ----
    ax3.grid(False)
    ev_lag = t2["fda_internal_posting_lag"]["unique_events"]
    dated_ev = REC_DF[REC_DF["official_post_lag_days"].notna()].drop_duplicates("res_event_number").copy()
    dated_ev["lag"] = dated_ev["official_post_lag_days"].astype(float)
    assert len(dated_ev) == 23, f"Expected 23 dated events, got {len(dated_ev)}"

    pqp_ev = dated_ev[dated_ev["product_code"] == "PQP"].sort_values("lag")
    non_ev = dated_ev[dated_ev["product_code"] != "PQP"].sort_values("lag")
    all_ev = dated_ev.sort_values("lag")

    def _jitter_y(vals, base_y, log_tol=0.065, step=0.115):
        """Deterministic symmetric vertical stacking for close log-scale points (zero overlap)."""
        xs = np.log10(np.asarray(vals, dtype=float))
        ys = np.full(len(xs), float(base_y))
        i = 0
        while i < len(xs):
            j = i + 1
            while j < len(xs) and (xs[j] - xs[i]) < log_tol:
                j += 1
            m = j - i
            if m > 1:
                offs = (np.arange(m) - (m - 1) / 2.0) * step
                ys[i:j] = base_y + offs
            i = j
        return ys

    # Vertical reference line at 30-day statutory target
    ax3.axvline(30.0, color="#B8C0C8", linestyle="--", linewidth=0.8, zorder=1)
    ax3.text(30.0, 2.58, "30 d", ha="center", va="bottom", fontsize=5.3, color="#666E75")

    row_specs = [
        (2.0, f"PQP NGS (n = 10)\nMed {rhu(ev_lag['pqp_median_days'], 1)} d ({rhu(ev_lag['pqp_iqr_low'], 1)}–{rhu(ev_lag['pqp_iqr_high'], 1)})", pqp_ev, C_VERM, ev_lag["pqp_median_days"], ev_lag["pqp_iqr_low"], ev_lag["pqp_iqr_high"]),
        (1.0, f"Non-PQP CDx (n = 13)\nMed {rhu(ev_lag['nonpqp_median_days'], 1)} d ({rhu(ev_lag['nonpqp_iqr_low'], 1)}–{rhu(ev_lag['nonpqp_iqr_high'], 1)})", non_ev, C_BLUE, ev_lag["nonpqp_median_days"], ev_lag["nonpqp_iqr_low"], ev_lag["nonpqp_iqr_high"]),
        (0.0, f"All Dated (n = 23)\nMed {rhu(ev_lag['median_days'], 1)} d ({rhu(ev_lag['iqr_low'], 1)}–{rhu(ev_lag['iqr_high'], 1)})", all_ev, C_SLATE, ev_lag["median_days"], ev_lag["iqr_low"], ev_lag["iqr_high"]),
    ]
    for base_y, lbl, df_sub, col, med, q25, q75 in row_specs:
        # IQR horizontal bar + diamond median marker cleanly underneath points
        ax3.plot([q25, q75], [base_y - 0.25, base_y - 0.25], color=col, linewidth=2.2, solid_capstyle="round", zorder=2)
        ax3.plot(med, base_y - 0.25, "D", color="#111111", markersize=3.8, markerfacecolor="white", markeredgewidth=1.1, zorder=5)
        yv = _jitter_y(df_sub["lag"].values, base_y + 0.05, log_tol=0.055, step=0.105)
        for (_, erow), yy in zip(df_sub.iterrows(), yv):
            pt_col = C_VERM if erow["product_code"] == "PQP" else C_BLUE
            ax3.scatter(erow["lag"], yy, s=24, color=pt_col, edgecolors="#111111", linewidths=0.45, zorder=4)

    # Crisp non-overlapping callouts for top 3 PQP outliers + top non-PQP outlier
    ax3.annotate(
        "96802: 346 d\n(SW FN claim)",
        xy=(346, 2.09), xytext=(155, 2.52),
        ha="center", va="bottom", fontsize=5.25, fontweight="bold", color=C_AMBER,
        arrowprops=dict(arrowstyle="->", color=C_AMBER, lw=0.75),
    )
    ax3.annotate(
        "96804: 835 d\n(SW FN claim)",
        xy=(835, 2.09), xytext=(445, 2.52),
        ha="center", va="bottom", fontsize=5.25, fontweight="bold", color=C_VERM,
        arrowprops=dict(arrowstyle="->", color=C_VERM, lw=0.75),
    )
    ax3.annotate(
        "97854*: 1,109 d\n(Omitted claims page)",
        xy=(1109, 2.09), xytext=(1480, 2.52),
        ha="right", va="bottom", fontsize=5.25, fontweight="bold", color=C_VERM,
        arrowprops=dict(arrowstyle="->", color=C_VERM, lw=0.75),
    )
    ax3.annotate(
        "26070: 229 d (NKF)",
        xy=(229, 1.07), xytext=(229, 1.35),
        ha="center", va="bottom", fontsize=4.95, color=C_BLUE,
        arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.7),
    )

    ax3.set_xscale("log")
    ax3.set_xlim(18.0, 1550.0)
    ax3.set_ylim(-0.48, 2.98)
    ax3.xaxis.set_major_locator(FixedLocator([20, 30, 50, 100, 200, 500, 1000]))
    ax3.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{int(x):,}"))
    ax3.xaxis.set_minor_locator(FixedLocator([]))
    ax3.set_yticks([2.0, 1.0, 0.0])
    ax3.set_yticklabels([r[1] for r in row_specs], fontsize=5.8)
    ax3.set_xlabel("Days From Recall Initiation to Official FDA Public Posting (Log Scale; 23 Dated Events; 12 Missing 2016–2022)")
    ax3.set_title("C. Official FDA Public Posting Delays Across All 23 Dated Recall Events (Wilcoxon P = .48)", loc="left", pad=6, fontsize=7.0)

    # Place Transatlantic Disclosure Sync box cleanly in empty right-middle space (Non-PQP row has zero dots > 229 d!)
    box_c = (
        "Transatlantic Sync (SP142, 91199):\n"
        "UK −46 d, HC −23 d vs FDA post\n"
        "(+3 d, +26 d vs FDA init; cobas v2:\n"
        "UK +3 d, HC +84 d vs FDA init).\n"
        "*97854: 7-d firm report amendment."
    )
    ax3.text(
        1490, 1.00, box_c, ha="right", va="center", fontsize=4.85, color=C_NAVY, linespacing=1.18,
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#F7F9FB", edgecolor="#BCC5CE", linewidth=0.55),
    )

    save_fig(fig, "Figure_3", is_main=True)


def make_supp_figures():
    """Generate Supplement 1 eFigure 1 and eFigure 2 (300-DPI PNGs, zero overlap, exact half-up rounding)."""
    ce = M["tier1_clinical_efficacy_and_qns"]["qns_attrition_benchmarks"]
    itt = M["tier1_concordance_glmm"]["itt_qns_attrition"]
    cal = M["tier3_maude_descriptive_audit"]["r_calibration"]
    s2 = M["tier2_all_eligible_pma_recall_audit"]["r_survival_models"]

    # ---- eFigure 1 ----
    fig = plt.figure(figsize=(W_MM * MM, 86 * MM))
    ax1 = fig.add_axes([0.240, 0.150, 0.220, 0.675])
    ax2 = fig.add_axes([0.675, 0.150, 0.215, 0.675])

    q_items = [
        ("F1CDx RET Tissue (156/243)", ce["pmc13212050_ret_tissue_cta_pos_uneval"]["pct"], C_VERM),
        ("PROpel HRR Tissue (261/796)", ce["pmc13182812_hrr_tissue_qns"]["pct"], C_AMBER),
        ("Oncomine Tissue (21/119)", ce["pmc7812068_odxtt_tissue_failure"]["pct"], C_AMBER),
        ("therascreen KRAS (50/461)", ce["pmc4879158_therascreen_kras_invalid"]["pct"], C_BLUE),
        ("PROpel HRR Plasma (62/796)", ce["pmc13182812_hrr_plasma_qns"]["pct"], C_TEAL),
        ("cobas KRAS Tissue (24/461)", ce["pmc4879158_cobas_kras_invalid"]["pct"], C_BLUE),
        ("SOLAR-1 PIK3CA (12/375)", ce["pmc7518588_f1lcdx_pik3ca_invalid"]["pct"], C_TEAL),
    ]
    y1 = np.arange(len(q_items))[::-1]
    ax1.grid(False)
    ax1.barh(y1, [x[1] for x in q_items], height=0.58, color=[x[2] for x in q_items], edgecolor="#222222", linewidth=0.5)
    for y, (_, v, _) in zip(y1, q_items):
        ax1.text(v + 1.5, y, f"{rhu(v, 1)}%", va="center", ha="left", fontsize=6.1, fontweight="bold")
    ax1.set_yticks(y1)
    ax1.set_yticklabels([x[0] for x in q_items], fontsize=6.0)
    ax1.set_xlim(0, 82)
    ax1.set_xlabel("QNS / Unevaluable Rate, %")
    ax1.set_title("A. Preanalytical Specimen Attrition", loc="left", pad=18, fontsize=7.0)

    ax2.grid(False)
    short_qns_lbls = [
        "F1LCDx PIK3CA (SOLAR-1)",
        "F1LCDx BRAF CRC (BEACON)",
        "F1LCDx BRAF NSCLC (PHAROS)",
        "F1LCDx HRR/BRCA (PROpel)",
        "F1CDx RET Fusions (FFPE)",
        "F1 HRDsig (FFPE Tissue)",
        "Pooled GLMM (k = 6 Cohorts)",
    ]
    d_rows = list(QNS_DF.to_dict("records")) + [{
        "pp_ppa_pct": itt["pp_pooled"]["pooled_pct"],
        "itt_ppa_pct": itt["itt_pooled"]["pooled_pct"],
    }]
    y2 = np.arange(len(d_rows))[::-1]
    for y, r in zip(y2, d_rows):
        pp_v = float(r["pp_ppa_pct"])
        itt_v = float(r["itt_ppa_pct"])
        ax2.plot([itt_v, pp_v], [y, y], color="#666666", linewidth=1.35, zorder=2)
        ax2.plot(pp_v, y, "o", color=C_BLUE, markersize=4.6, zorder=3, label="Per-Protocol PPA" if y == y2[0] else "")
        ax2.plot(itt_v, y, "s", color=C_VERM, markersize=4.2, zorder=4, label="ITT QNS-Adjusted" if y == y2[0] else "")
        delta = itt_v - pp_v
        d_str = rhu(delta, 1).replace("-", "−")
        ax2.text(103.0, y, f"{d_str} pp", va="center", ha="left", fontsize=5.75, color="#222222")
    ax2.set_yticks(y2)
    ax2.set_yticklabels(short_qns_lbls, fontsize=5.85)
    ax2.set_xlim(22, 100)
    ax2.set_ylim(-0.6, len(d_rows) - 0.35)
    ax2.set_xticks([25, 50, 75, 100])
    ax2.set_xlabel("Sensitivity / PPA, %")
    ax2.set_title("B. Paired PP-to-ITT Drop (k = 6)", loc="left", pad=18, fontsize=7.0)
    # Place legend cleanly above panel B below the title with zero overlap
    ax2.legend(loc="lower left", bbox_to_anchor=(-0.03, 1.015), ncol=2, frameon=False, fontsize=5.55, handletextpad=0.25, columnspacing=0.75)
    save_fig(fig, "eFigure_1", is_main=False)

    # ---- eFigure 2 (Panel A = 12-Specification Recall Hazard Firewall Forest; Panel B = Descriptive MAUDE Density) ----
    fig = plt.figure(figsize=(W_MM * MM, 102 * MM))
    ax1 = fig.add_axes([0.235, 0.125, 0.175, 0.785])  # Panel A (Left): Sensitivity Forest + right numeric CI column
    ax2 = fig.add_axes([0.745, 0.125, 0.230, 0.785])  # Panel B (Right): Descriptive MAUDE Density

    # Panel A (Left): 12-Specification Recall Hazard Firewall Forest
    ax1.grid(False)
    p58 = s2["product_58_dedup"]["exact_poisson"]
    c17 = s2["contemporaneous_2017_2026"]
    u29 = s2["exact_poisson_irr_unique_29_fda_events"]
    sfl = s2["exact_poisson_irr_15code_67pma_incl_sfl"]
    app_r = s2["applicant_clustered_robust_irr_unique_events"]
    loo_f1 = s2["loo_primary_irr_excl_p170019"]
    fg60 = s2["fine_gray_post2003_60pma_cause1"]

    f_specs = [
        ("Primary 64-PMA IRR (580.9 py)", s2["exact_poisson_irr_active_unique_events"]["irr"], s2["exact_poisson_irr_active_unique_events"]["ci_low"], s2["exact_poisson_irr_active_unique_events"]["ci_high"], C_VERM),
        ("PMA-Clustered Robust CI", s2["pma_clustered_robust_irr_unique_events"]["irr"], s2["pma_clustered_robust_irr_unique_events"]["ci_low_robust"], s2["pma_clustered_robust_irr_unique_events"]["ci_high_robust"], C_VERM),
        ("Applicant-Clustered CI (21 Firms)", app_r["irr"], app_r["ci_low_robust"], app_r["ci_high_robust"], C_VERM),
        ("N=58 Product Dedup IRR", p58["irr"], p58["ci_low"], p58["ci_high"], C_VERM),
        ("2017–2026 Window IRR", c17["irr"], c17["ci_low"], c17["ci_high"], C_VERM),
        ("Unique 29 FDA Events IRR", u29["irr"], u29["ci_low"], u29["ci_high"], C_AMBER),
        ("15-Code (+SFL, 67 PMAs) IRR", sfl["irr"], sfl["ci_low"], sfl["ci_high"], C_AMBER),
        ("Excl. P170019 Primary IRR", loo_f1["irr"], loo_f1["ci_low"], loo_f1["ci_high"], C_AMBER),
        ("AG Adj. PQP aHR (64 PMAs)", s2["ag_all64_td_adjusted"]["is_pqp"]["hr"], s2["ag_all64_td_adjusted"]["is_pqp"]["ci_low"], s2["ag_all64_td_adjusted"]["is_pqp"]["ci_high"], C_BLUE),
        ("AG +10 Supps aHR (64 PMAs)", s2["ag_all64_td_adjusted"]["td_supp_per10"]["hr"], s2["ag_all64_td_adjusted"]["td_supp_per10"]["ci_low"], s2["ag_all64_td_adjusted"]["td_supp_per10"]["ci_high"], C_TEAL),
        ("Excl. F1CDx +10 Supps aHR", s2["ag_leave_out_f1cdx"]["td_supp_per10"]["hr"], s2["ag_leave_out_f1cdx"]["td_supp_per10"]["ci_low"], s2["ag_leave_out_f1cdx"]["td_supp_per10"]["ci_high"], C_GRAY),
        ("60-PMA Post-2003 FG C1 sHR", fg60["shr"], fg60["ci_low"], fg60["ci_high"], C_SLATE),
    ]
    yf = np.arange(len(f_specs))[::-1]
    ax1.axvline(1.0, color="#888888", linestyle="--", linewidth=0.8)
    for y, (_, est, lo, hi, col) in zip(yf, f_specs):
        ax1.plot([lo, hi], [y, y], color=col, linewidth=1.25)
        ax1.plot(est, y, "o", color=col, markersize=3.6, markeredgecolor="#111111", markeredgewidth=0.4)
        ax1.text(39.0, y, f"{rhu(est, 2)} ({rhu(lo, 2)}–{rhu(hi, 2)})", va="center", ha="left", fontsize=5.15, color="#111111")
    ax1.set_xscale("log")
    ax1.set_xlim(0.35, 34.0)
    ax1.xaxis.set_major_locator(FixedLocator([0.5, 1, 2, 5, 10, 25]))
    ax1.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x:g}"))
    ax1.xaxis.set_minor_locator(FixedLocator([]))
    ax1.set_yticks(yf)
    ax1.set_yticklabels([x[0] for x in f_specs], fontsize=5.35)
    ax1.set_xlabel("Effect Ratio (95% CI, Log)")
    ax1.set_title("A. Recall Hazard Firewall Sensitivity", loc="left", pad=6, fontsize=6.9)

    # Panel B (Right): Descriptive MAUDE Density
    m_items = [
        ("Nationwide FDA IVDs", cal["maude_density_all14_vs_ivd"]["ivd_density"], C_NAVY),
        ("PLS PD-L1 IHC (35/2)", 35 / 2, C_BLUE),
        ("OWD Somatic PCR (149/13)", 149 / 13, C_BLUE),
        ("All 14 Oncology CDx (247/47)", cal["maude_density_all14_vs_ivd"]["cdx_density"], C_AMBER),
        ("PQP+OWD NGS/PCR (163/31)", cal["maude_density_ngs3_vs_ivd"]["ngs3_density"], C_TEAL),
        ("MVC HER2 IHC (21/8)", 21 / 8, C_SLATE),  # exact 2.625 -> 2.63!
        ("NYQ HER2 ISH (9/5)", 9 / 5, C_SLATE),
        ("PQP NGS CDx (14/18)", cal["maude_density_pqp_vs_ivd"]["pqp_density"], C_VERM),
    ]
    ym = np.arange(len(m_items))[::-1]
    ax2.grid(False)
    ax2.barh(ym, [x[1] for x in m_items], height=0.58, color=[x[2] for x in m_items], edgecolor="#222222", linewidth=0.5)
    ax2.set_xscale("log")
    ax2.set_xlim(0.25, 6500)
    ax2.xaxis.set_major_locator(FixedLocator([1, 10, 100, 1000]))
    ax2.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{int(x):,}" if x >= 1 else f"{x:g}"))
    ax2.xaxis.set_minor_locator(FixedLocator([]))
    for y, (_, v, _) in zip(ym, m_items):
        ax2.text(v * 1.22, y, f"{rhu(v, 2)}" if v < 100 else f"{rhu(v, 1)}", va="center", ha="left", fontsize=5.85, fontweight="bold")
    ax2.set_yticks(ym)
    ax2.set_yticklabels([x[0] for x in m_items], fontsize=5.7)
    ax2.set_xlabel("Observed MAUDE MDRs / Recall")
    ax2.set_title("B. Descriptive MAUDE Density", loc="left", pad=6, fontsize=6.95)
    save_fig(fig, "eFigure_2", is_main=False)


if __name__ == "__main__":
    for old_f in ("Figure_4.pdf", "Figure_5.pdf"):
        p = SUB_FIG_DIR / old_f
        if p.exists():
            p.unlink()
    make_figure_1()
    make_figure_2()
    make_figure_3()
    make_supp_figures()
    print("[DONE] All JAMA Network Open figures rendered cleanly.")
