#!/usr/bin/env python3
"""Build publication-grade Stage-3 diploid validation figures for Study 65:
  1. figures/study65_lead1_seima_turbino_diploid.png
  2. figures/study65_lead2_kotias_klde_diploid.png
"""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
LEAD1 = OUT / "lead1"
LEAD2 = OUT / "lead2"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def load_tsv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def build_lead1_figure() -> Path:
    pairs = {r["pair"]: r for r in load_tsv(LEAD1 / "stage3_pair_summary.tsv")}
    haproh = {r["sample_id"]: r for r in load_tsv(LEAD1 / "stage3_raw_haproh_summary.tsv")}
    raw_ver = load_tsv(LEAD1 / "stage3_raw_bam_verification.tsv")
    neg_ver = load_tsv(LEAD1 / "stage3_negctrl_raw_verification.tsv")
    ne_tbl = {r["group"]: r for r in load_tsv(OUT / "stage3_small_deme_ne_calibration.tsv")}

    fig = plt.figure(figsize=(14.5, 8.2), dpi=220)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.25, 1.0], height_ratios=[1.05, 1.0],
                          wspace=0.30, hspace=0.36, left=0.16, right=0.97, top=0.89, bottom=0.09)
    ax_a = fig.add_subplot(gs[:, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 1])

    fig.suptitle(
        "Study 65 — Lead 1: Stage-3 Diploid Validation of Seima-Turbino (Rostovka ↔ Tatarka-Hill, 1,210.5 km)",
        fontsize=12.5, fontweight="bold", y=0.96,
    )
    fig.text(
        0.5, 0.922,
        "Cross-site Rostovka × Tatarka-Hill IBD falls below the 3,280.4 km Chuiya (I20528) Yakutia_LNBA founder ceiling; "
        "within-site Tatarka-Hill triad (incl. rescued I10998 × I20305) rises 3.4–4.2× above ceiling",
        ha="center", fontsize=9.2, color="#333333",
    )

    # Panel A: Horizontal bars of ancIBD >= 12 cM (non-ROH + ROH overlap) + >=20 cM annotation
    order = [
        ("I20305 x I20549", "Tatarka: I20305 × I20549\n(within-site, GP99 0.85/0.94)", "#1b6ca8", False),
        ("I10998 x I20305", "Tatarka: I10998 × I20305 ★\n(NEW rescue; 0-diff C4b1 mt)", "#0d8a5f", False),
        ("I10998 x I20549", "Tatarka: I10998 × I20549\n(within-site, GP99 0.91/0.94)", "#1b6ca8", False),
        ("I10998 x I20547", "Tatarka: I10998 × I20547\n(below-floor GP99 0.46)", "#7b8a97", True),
        ("I20547 x I20549", "Tatarka: I20547 × I20549\n(below-floor GP99 0.46)", "#7b8a97", True),
        ("I20305 x I20547", "Tatarka: I20305 × I20547\n(below-floor GP99 0.46)", "#7b8a97", True),
        ("I20528 x I32545", "NEG CTRL: Rostovka × Chuiya\nI32545 × I20528 (3,280.4 km)", "#c0392b", False),
        ("I10998 x I32545", "Cross-site: Rostovka × I10998\n(1,210.5 km, focal)", "#d97706", False),
        ("I20549 x I32545", "Cross-site: Rostovka × I20549\n(1,210.5 km, focal)", "#d97706", False),
        ("I20305 x I32545", "Cross-site: Rostovka × I20305\n(1,210.5 km, focal)", "#d97706", False),
        ("I20305 x I20528", "NEG CTRL: Tatarka × Chuiya\nI20305 × I20528 (2,215.7 km)", "#c0392b", False),
        ("I20528 x I20549", "NEG CTRL: Tatarka × Chuiya\nI20549 × I20528 (2,215.7 km)", "#c0392b", False),
        ("I20547 x I32545", "Cross-site: Rostovka × I20547\n(1,210.5 km, GP99 0.46)", "#d97706", True),
        ("I20309 x I32545", "NEG CTRL: Rostovka × Glazkovo\nI32545 × I20309 (1,829 km)", "#9ca3af", False),
        ("I23448 x I32545", "NEG CTRL: Rostovka × Belkachi\nI32545 × I23448 (3,294 km)", "#9ca3af", False),
        ("I32545 x I33398", "NEG CTRL: Rostovka × Rostovka\nI32545 × I33398 (0 km, gr. 7)", "#9ca3af", False),
    ]
    y_pos = np.arange(len(order))[::-1]
    ceil_val = float(pairs["I20528 x I32545"]["ancibd_sum12_cm"])

    ax_a.axvspan(0, ceil_val, color="#fde8e8", alpha=0.55, zorder=0)
    ax_a.axvline(ceil_val, color="#c0392b", linestyle="--", linewidth=1.6, zorder=2)
    ax_a.annotate(
        f"3,280 km Chuiya ceiling\n({ceil_val:.1f} cM ≥12 cM; max 22.1 cM)",
        xy=(ceil_val, 3.3), xytext=(ceil_val + 92, 5.2),
        color="#a31c1c", fontsize=8.2, fontweight="bold", va="center",
        bbox=dict(boxstyle="round,pad=0.3", fc="#fff5f5", ec="#c0392b", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.2),
        zorder=5,
    )

    for yi, (pkey, lbl, col, hatched) in zip(y_pos, order):
        r = pairs[pkey]
        s12 = float(r["ancibd_sum12_cm"])
        nr12 = float(r["ancibd_sum12_nonroh_cm"])
        roh12 = max(0.0, s12 - nr12)
        mx = float(r["ancibd_max_cm"])
        n12 = int(r["ancibd_n_ge12"])
        hatch = "///" if hatched else None
        ax_a.barh(yi, nr12, height=0.68, color=col, edgecolor="#222222", linewidth=0.5, hatch=hatch, zorder=3)
        if roh12 > 0.1:
            ax_a.barh(yi, roh12, left=nr12, height=0.68, color="#e5e7eb", edgecolor="#222222",
                      linewidth=0.5, hatch="...", zorder=3)
        txt = f"{s12:.1f} cM ({n12}tr, max {mx:.1f})" if s12 > 0 else f"0.0 cM (max {mx:.1f})"
        ax_a.text(s12 + 5, yi, txt, va="center", ha="left", fontsize=7.8, color="#1f2937")

    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels([x[1] for x in order], fontsize=7.8)
    ax_a.set_xlim(0, 495)
    ax_a.set_xlabel("Diploid ancIBD sum ≥ 12 cM (cM; ≥ 220 SNPs/cM)")
    ax_a.set_title("A. Diploid ancIBD ≥ 12 cM: Within-Site vs. Cross-Site vs. Negative Controls")
    ax_a.grid(axis="x", linestyle=":", alpha=0.45)

    leg_a = [
        mpatches.Patch(facecolor="#1b6ca8", edgecolor="#222", label="Promoted within-site Tatarka-Hill (GP99 ≥ 0.85)"),
        mpatches.Patch(facecolor="#0d8a5f", edgecolor="#222", label="Newly rescued diploid link (I10998 × I20305)"),
        mpatches.Patch(facecolor="#d97706", edgecolor="#222", label="Withheld cross-site Rostovka × Tatarka-Hill"),
        mpatches.Patch(facecolor="#c0392b", edgecolor="#222", label="3,280 / 2,216 km Yakutia_LNBA control (I20528)"),
        mpatches.Patch(facecolor="#e5e7eb", edgecolor="#222", hatch="...", label="ROH-overlapping portion of ≥ 12 cM IBD"),
    ]
    ax_a.legend(handles=leg_a, loc="lower right", fontsize=7.5, frameon=True, framealpha=0.95)

    # Panel B: Raw-BAM hapROH breakdown + MLE Ne
    roh_order = [
        ("I20549", "Tat.\nI20549", None),
        ("I10998", "Tat.\nI10998", None),
        ("I20547", "Tat.\nI20547", None),
        ("I20305", "Tat.\nI20305", None),
        ("I32545", "Rost.\nI32545", "I32545_Rostovka"),
        ("I20528", "Chuiya\nI20528", "I20528_Chuiya_SakhaBA"),
        ("I33398", "Rost.\nI33398", None),
        ("I20309", "Glazk.\nI20309", "I20309_SosnoviyMys2_Glazkovo"),
        ("I23448", "Belk.\nI23448", "I23448_Ogonyok_Belkachi"),
    ]
    x_b = np.arange(len(roh_order))
    b48, b812, b1220, b20 = [], [], [], []
    for sid, _, _ in roh_order:
        hr = haproh[sid]
        s4, s8, s12, s20 = float(hr["sum_roh_ge4_cm"]), float(hr["sum_roh_ge8_cm"]), float(hr["sum_roh_ge12_cm"]), float(hr["sum_roh_ge20_cm"])
        b48.append(max(0.0, s4 - s8))
        b812.append(max(0.0, s8 - s12))
        b1220.append(max(0.0, s12 - s20))
        b20.append(s20)
    b48, b812, b1220, b20 = map(np.array, (b48, b812, b1220, b20))
    ax_b.bar(x_b, b48, width=0.66, color="#93c5fd", edgecolor="#222", linewidth=0.4, label="4–8 cM")
    ax_b.bar(x_b, b812, bottom=b48, width=0.66, color="#3b82f6", edgecolor="#222", linewidth=0.4, label="8–12 cM")
    ax_b.bar(x_b, b1220, bottom=b48 + b812, width=0.66, color="#1d4ed8", edgecolor="#222", linewidth=0.4, label="12–20 cM")
    ax_b.bar(x_b, b20, bottom=b48 + b812 + b1220, width=0.66, color="#1e1b4b", edgecolor="#222", linewidth=0.4, label="≥ 20 cM")
    totals = b48 + b812 + b1220 + b20
    for xi, (sid, _, ne_key) in enumerate(roh_order):
        ax_b.text(xi, totals[xi] + 5, f"{totals[xi]:.0f}", ha="center", va="bottom", fontsize=7.7, fontweight="bold")
    ax_b.text(
        6.5, 148,
        f"hapROH MLE Ne:\n"
        f"Tatarka (4): {float(ne_tbl['Tatarka_Hill_4ind']['mle_ne']):.0f}\n"
        f"Rostovka I32545: {float(ne_tbl['I32545_Rostovka']['mle_ne']):.0f}\n"
        f"Chuiya I20528: {float(ne_tbl['I20528_Chuiya_SakhaBA']['mle_ne']):.0f}",
        fontsize=7.6, ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.32", fc="#f8fafc", ec="#94a3b8"),
    )
    ax_b.set_xticks(x_b)
    ax_b.set_xticklabels([x[1] for x in roh_order], fontsize=7.6)
    ax_b.set_ylim(0, 275)
    ax_b.set_ylabel("Raw-BAM hapROH sum ≥ 4 cM (cM)")
    ax_b.set_title("B. Raw-BAM hapROH Bottleneck Burden & MLE Deme Size (Ne)")
    ax_b.legend(loc="upper right", ncol=2, fontsize=7.4, frameon=True)
    ax_b.grid(axis="y", linestyle=":", alpha=0.45)

    # Panel C: Imputation-free raw-BAM R_tv inside vs outside tracts (Focal + Chuiya I20528 tracts!)
    rv_map = {}
    for r in raw_ver:
        rv_map.setdefault(r["pair"], {})[r["region"]] = r
    focal_pts = [
        ("I20305 x I20549", "Tatarka\nI20305×\nI20549", "#1b6ca8"),
        ("I10998 x I20305", "Tatarka ★\nI10998×\nI20305", "#0d8a5f"),
        ("I10998 x I20549", "Tatarka\nI10998×\nI20549", "#1b6ca8"),
        ("I10998 x I32545", "Cross-site\nI32545×\nI10998", "#d97706"),
        ("I20549 x I32545", "Cross-site\nI32545×\nI20549", "#d97706"),
        ("I20305 x I32545", "Cross-site\nI32545×\nI20305", "#d97706"),
    ]
    ch_tracts = [r for r in neg_ver if r["pair"] == "I20528 x I32545" and float(r["len_cm"]) >= 12.0]
    ch_in_rtv = sum(float(r["raw_R_tv"]) * int(r["raw_n_tv"]) for r in ch_tracts) / sum(int(r["raw_n_tv"]) for r in ch_tracts)
    ch_gw_rtv = float(ch_tracts[0]["gw_R_tv"])

    c_labels = [x[1] for x in focal_pts] + ["Chuiya\nI32545×\nI20528"]
    c_out = [float(rv_map[x[0]]["OUTSIDE"]["raw_R_tv"]) for x in focal_pts] + [ch_gw_rtv]
    c_in = [float(rv_map[x[0]]["INSIDE_GE8"]["raw_R_tv"]) for x in focal_pts] + [ch_in_rtv]
    c_cols = [x[2] for x in focal_pts] + ["#c0392b"]

    x_c = np.arange(len(c_labels))
    w = 0.34
    ax_c.bar(x_c - w / 2, c_out, width=w, color="#cbd5e1", edgecolor="#334155", linewidth=0.6, label="Outside tracts (GW baseline)")
    ax_c.bar(x_c + w / 2, c_in, width=w, color=c_cols, edgecolor="#111827", linewidth=0.6, label="Inside ancIBD tracts")
    for xi, (vo, vi) in enumerate(zip(c_out, c_in)):
        ax_c.text(xi - w / 2, vo + 0.015, f"{vo:.2f}", ha="center", va="bottom", fontsize=7.0, color="#475569")
        ax_c.text(xi + w / 2, vi + 0.015, f"{vi:.2f}", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#111827")
    ax_c.set_xticks(x_c)
    ax_c.set_xticklabels(c_labels, fontsize=7.2)
    ax_c.set_ylim(0.35, 0.96)
    ax_c.set_ylabel("Imputation-free raw-BAM R_tv")
    ax_c.set_title("C. Raw-BAM R_tv Inside vs. Outside Tracts")
    ax_c.legend(loc="lower right", fontsize=7.6, frameon=True)
    ax_c.grid(axis="y", linestyle=":", alpha=0.45)

    out_png = FIG / "study65_lead1_seima_turbino_diploid.png"
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    return out_png


def build_lead2_figure() -> Path:
    wins = load_tsv(LEAD2 / "stage3_direct_diploid_windows.tsv")
    king = load_tsv(LEAD2 / "stage3_direct_diploid_king_ibs0.tsv")
    pairs = {r["pair"]: r for r in load_tsv(LEAD2 / "stage3_pair_summary.tsv")}
    ne_tbl = {r["group"]: r for r in load_tsv(OUT / "stage3_small_deme_ne_calibration.tsv")}

    fig = plt.figure(figsize=(14.2, 8.4), dpi=220)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.12, 1.0], width_ratios=[1.15, 1.0],
                          wspace=0.28, hspace=0.40, left=0.07, right=0.97, top=0.855, bottom=0.09)
    ax_a = fig.add_subplot(gs[0, :])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_c = fig.add_subplot(gs[1, 1])

    fig.suptitle(
        "Study 65 — Lead 2: Imputation-Free WGS & Diploid Audit of Kotias Klde Mesolithic CHG (KK1.SG × NEO281.SG, ~9,678 BP)",
        fontsize=12.0, fontweight="bold", y=0.965,
    )
    fig.text(
        0.5, 0.912,
        "Direct diploid genotyping breaks apart Wave 5's 165 cM / 92 cM pseudo-haploid tracts while corroborating 11 genuine 8.2–15.1 cM haplotypes\n"
        "whose total (39.4 cM ≥ 12 cM, 0 ≥ 16 cM) falls inside the Ne ≈ 407 Mesolithic CHG small-deme expectation",
        ha="center", fontsize=8.9, color="#333333",
    )

    # Panel A: Unbiased direct diploid DP>=6 IBS0% across all 11 ancIBD>=8 cM tracts vs Wave 5 chr4/chr18 vs GW outside
    win_map = {r["label"]: r for r in wins}
    anc_wins = sorted(
        [r for r in wins if r["label"].startswith("ancIBD_t")],
        key=lambda r: (int(r["chrom"]), float(r["start_cm"])),
    )
    bars = []
    for r in anc_wins:
        lcm = float(r["end_cm"]) - float(r["start_cm"])
        col = "#0d8a5f" if lcm >= 12.0 else "#3b82f6"
        bars.append((f"chr{r['chrom']}\n{float(r['start_cm']):.0f}–{float(r['end_cm']):.0f}\n({lcm:.1f} cM)",
                     float(r["ibs0_all_pct"]), float(r["ibs0_tv_pct"]), int(r["n_dp6_all"]), col))

    # Add pooled inside >=12, Wave 5 chr4/chr18, and outside baseline
    k_map = {(r["pair"], r["region"], int(r["min_dp"]), r["markers"]): r for r in king}
    bars.append(("Pooled\n≥12 cM\n(3 tracts)",
                 float(k_map[("KK1 x NEO281", "POOLED_ancIBD_GE12", 6, "ALL")]["ibs0_pct"]),
                 float(k_map[("KK1 x NEO281", "POOLED_ancIBD_GE12", 6, "TV")]["ibs0_pct"]),
                 int(k_map[("KK1 x NEO281", "POOLED_ancIBD_GE12", 6, "ALL")]["n_sites"]), "#065f46"))
    bars.append(("Wave 5\nchr4 full\n(165 cM)",
                 float(win_map["S64_chr4_full"]["ibs0_all_pct"]),
                 float(win_map["S64_chr4_full"]["ibs0_tv_pct"]),
                 int(win_map["S64_chr4_full"]["n_dp6_all"]), "#dc2626"))
    bars.append(("Wave 5\nchr18 full\n(92 cM)",
                 float(win_map["S64_chr18_full"]["ibs0_all_pct"]),
                 float(win_map["S64_chr18_full"]["ibs0_tv_pct"]),
                 int(win_map["S64_chr18_full"]["n_dp6_all"]), "#dc2626"))
    bars.append(("Outside\nancIBD ≥8\n(GW base)",
                 float(k_map[("KK1 x NEO281", "OUTSIDE_ancIBD_GE8", 6, "ALL")]["ibs0_pct"]),
                 float(k_map[("KK1 x NEO281", "OUTSIDE_ancIBD_GE8", 6, "TV")]["ibs0_pct"]),
                 int(k_map[("KK1 x NEO281", "OUTSIDE_ancIBD_GE8", 6, "ALL")]["n_sites"]), "#64748b"))

    x_a = np.arange(len(bars))
    vals_all = [b[1] for b in bars]
    cols_a = [b[4] for b in bars]
    ax_a.bar(x_a, vals_all, width=0.68, color=cols_a, edgecolor="#111827", linewidth=0.5, zorder=3)
    gw_out = float(k_map[("KK1 x NEO281", "OUTSIDE_ancIBD_GE8", 6, "ALL")]["ibs0_pct"])
    ax_a.axhline(gw_out, color="#64748b", linestyle="--", linewidth=1.2, zorder=2)
    ax_a.axvline(11.5, color="#94a3b8", linestyle=":", linewidth=1.1)
    for xi, (_, va, vt, na, _) in enumerate(bars):
        ax_a.text(xi, va + 0.12, f"{va:.2f}%", ha="center", va="bottom", fontsize=7.3, fontweight="bold")
    ax_a.set_xticks(x_a)
    ax_a.set_xticklabels([b[0] for b in bars], fontsize=7.4)
    ax_a.set_ylim(0, 5.25)
    ax_a.set_ylabel("Unbiased Direct Diploid IBS0 (%)\n(DP ≥ 6, zero GQ het-bias)")
    ax_a.set_title("A. Imputation-Free Direct Diploid IBS0 (DP ≥ 6): Real 8–15 cM Haplotypes vs. Wave 5 Pseudo-Haploid Over-Extensions")
    ax_a.grid(axis="y", linestyle=":", alpha=0.45)

    leg_la = [
        mpatches.Patch(facecolor="#0d8a5f", edgecolor="#111", label="ancIBD ≥ 12 cM tract (3 tracts, 39.4 cM)"),
        mpatches.Patch(facecolor="#3b82f6", edgecolor="#111", label="ancIBD 8–12 cM tract (8 tracts, 73.4 cM)"),
        mpatches.Patch(facecolor="#dc2626", edgecolor="#111", label="Wave 5 pseudo-haploid span (collapsed by IBS0)"),
        mpatches.Patch(facecolor="#64748b", edgecolor="#111", label="Genome-wide outside-tract baseline (4.23%)"),
    ]
    ax_a.legend(handles=leg_la, loc="upper left", ncol=2, fontsize=7.8, frameon=True)

    # Panel B: Observed KK1 x NEO281 vs Wright-Fisher small-deme expectations
    kn = pairs["KK1 x NEO281"]
    obs_vals = [float(kn["ancibd_sum4_cm"]), float(kn["ancibd_sum8_cm"]),
                float(kn["ancibd_sum12_cm"]), float(kn["ancibd_sum16_cm"])]
    ne407 = ne_tbl["KK1_plus_NEO281_KotiasMeso"]
    ne407_dt = ne_tbl["KK1_plus_NEO281_dt100yr"]
    ne532 = ne_tbl["KK1_KotiasMeso"]
    e407 = [float(ne407["exp_4pair_sum4_cm"]), float(ne407["exp_4pair_sum8_cm"]),
            float(ne407["exp_4pair_sum12_cm"]), float(ne407["exp_4pair_sum16_cm"])]
    e407_dt = [float(ne407_dt["exp_4pair_sum4_cm"]), float(ne407_dt["exp_4pair_sum8_cm"]),
               float(ne407_dt["exp_4pair_sum12_cm"]), float(ne407_dt["exp_4pair_sum16_cm"])]
    e532 = [float(ne532["exp_4pair_sum4_cm"]), float(ne532["exp_4pair_sum8_cm"]),
            float(ne532["exp_4pair_sum12_cm"]), float(ne532["exp_4pair_sum16_cm"])]

    x_b = np.arange(4)
    wb = 0.19
    ax_b.bar(x_b - 1.5 * wb, obs_vals, width=wb, color="#0d8a5f", edgecolor="#111", linewidth=0.6,
             label="Observed KK1 × NEO281")
    ax_b.bar(x_b - 0.5 * wb, e532, width=wb, color="#93c5fd", edgecolor="#1e3a8a", linewidth=0.5,
             label="Unrelated E[IBD], Ne=532 (KK1 only, dt=0)")
    ax_b.bar(x_b + 0.5 * wb, e407_dt, width=wb, color="#fbbf24", edgecolor="#78350f", linewidth=0.5,
             label="Unrelated E[IBD], Ne=407 (joint, dt=100 yr)")
    ax_b.bar(x_b + 1.5 * wb, e407, width=wb, color="#f87171", edgecolor="#7f1d1d", linewidth=0.5,
             label="Unrelated E[IBD], Ne=407 (joint, dt=0)")
    for xi, (vo, ve) in enumerate(zip(obs_vals, e407)):
        ax_b.text(xi - 1.5 * wb, vo + 7, f"{vo:.1f}", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#065f46")
        ax_b.text(xi + 1.5 * wb, ve + 7, f"{ve:.1f}", ha="center", va="bottom", fontsize=7.0, color="#991b1b")
    ax_b.set_xticks(x_b)
    ax_b.set_xticklabels(["Sum ≥ 4 cM", "Sum ≥ 8 cM", "Sum ≥ 12 cM", "Sum ≥ 16 cM"], fontsize=8.5)
    ax_b.set_ylim(0, 425)
    ax_b.set_ylabel("Total Autosomal IBD (cM)")
    ax_b.set_title("B. Observed IBD vs. Unrelated Small-Deme Expectation (hapROH MLE Ne)")
    ax_b.legend(loc="upper right", fontsize=7.4, frameon=True)
    ax_b.grid(axis="y", linestyle=":", alpha=0.45)

    # Panel C: Unbiased direct diploid KING-robust phi across strata + uniparental/temporal summary
    phi_specs = [
        ("Inside ≥12 cM\n(DP≥8, n=269)", float(k_map[("KK1 x NEO281", "POOLED_ancIBD_GE12", 8, "ALL")]["phi_king_robust"]), "#065f46"),
        ("Inside ≥8 cM\n(DP≥6, n=4,156)", float(k_map[("KK1 x NEO281", "POOLED_ancIBD_GE8", 6, "ALL")]["phi_king_robust"]), "#0d8a5f"),
        ("Wave 5 chr4\n(DP≥6, n=5,537)", float(win_map["S64_chr4_full"]["phi_king_win"]), "#dc2626"),
        ("Genome-wide ALL\n(DP≥6, n=122k)", float(k_map[("KK1 x NEO281", "GENOME_WIDE", 6, "ALL")]["phi_king_robust"]), "#334155"),
        ("Genome-wide TV\n(DP≥6, n=22.5k)", float(k_map[("KK1 x NEO281", "GENOME_WIDE", 6, "TV")]["phi_king_robust"]), "#475569"),
        ("Outside ≥8 cM\n(DP≥6, n=118k)", float(k_map[("KK1 x NEO281", "OUTSIDE_ancIBD_GE8", 6, "ALL")]["phi_king_robust"]), "#64748b"),
    ]
    y_c = np.arange(len(phi_specs))[::-1]
    ax_c.axvline(0.0, color="#111827", linewidth=0.9)
    ax_c.axvline(0.25, color="#065f46", linestyle="--", linewidth=1.0, alpha=0.7)
    ax_c.text(0.254, 3.05, "IBD1\n(0.25)", fontsize=7.3, color="#065f46", va="center", fontweight="bold")
    ax_c.axvline(0.03125, color="#b45309", linestyle=":", linewidth=1.0, alpha=0.8)
    ax_c.text(0.035, 0.85, "4th-deg\n(0.031)", fontsize=7.0, color="#b45309", va="center")

    for yi, (lbl, val, col) in zip(y_c, phi_specs):
        ax_c.barh(yi, val, height=0.58, color=col, edgecolor="#111827", linewidth=0.5, zorder=3)
        off = 0.008 if val >= 0 else -0.008
        ha = "left" if val >= 0 else "right"
        ax_c.text(val + off, yi, f"{val:+.4f}", va="center", ha=ha, fontsize=7.8, fontweight="bold")
    ax_c.set_yticks(y_c)
    ax_c.set_yticklabels([p[0] for p in phi_specs], fontsize=7.8)
    ax_c.set_xlim(-0.085, 0.345)
    ax_c.set_xlabel("Unbiased Symmetric-DP KING-Robust Kinship (φ)")
    ax_c.set_title("C. Direct Diploid φ_KING & Uniparental Divergence")
    ax_c.grid(axis="x", linestyle=":", alpha=0.45)

    # Compact summary callout box inside Panel C bottom-right
    ax_c.text(
        0.98, 0.04,
        "Uniparentals & X:\n"
        "• mtDNA: H13c + 16129A, 1 coding diff\n"
        "  (10289:G→A in KK1; +9420.1ACA NEO281)\n"
        "• chrY: J2a1 vs J2b (jaccard = 0.252)\n"
        "• ancIBD_chrX ≥ 8 cM: 0.0 cM\n"
        "• SATP (3,600 yr): dt=125 gen → E[≥12]=0",
        transform=ax_c.transAxes, ha="right", va="bottom", fontsize=7.1,
        bbox=dict(boxstyle="round,pad=0.35", fc="#f8fafc", ec="#94a3b8", alpha=0.95),
    )

    out_png = FIG / "study65_lead2_kotias_klde_diploid.png"
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    return out_png


def main() -> int:
    p1 = build_lead1_figure()
    p2 = build_lead2_figure()
    print(f"Wrote {p1}")
    print(f"Wrote {p2}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
