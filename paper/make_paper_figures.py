#!/usr/bin/env python3
"""
Generate five publication-grade vector PDF figures directly from tracked TSVs:
  - paper/figures/fig1_adaptive_screening_and_attrition.pdf
  - paper/figures/fig2_calendar_graphs_and_family_ranking.pdf
  - paper/figures/fig3_modern_placement_and_diploid_loci.pdf
  - paper/figures/fig4_trio_identifiability_and_copy_resolution.pdf
  - paper/figures/fig5_forensic_qc_and_npu_acceleration.pdf
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
from statistics import mean

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np

PAPER_DIR = Path(__file__).resolve().parent
REPO_ROOT = PAPER_DIR.parent
FIG_DIR = PAPER_DIR / "figures"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def set_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.6,
        "axes.titlesize": 9.6,
        "axes.labelsize": 8.6,
        "xtick.labelsize": 7.9,
        "ytick.labelsize": 7.9,
        "legend.fontsize": 7.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def make_fig1(jg_root: Path) -> None:
    pac_val = read_tsv(REPO_ROOT / "02_pacific/adaptive/outputs/pacific/validation.tsv")
    vik_val = read_tsv(REPO_ROOT / "03_adaptive_kinship/outputs/viking/validation.tsv")
    med_val = read_tsv(REPO_ROOT / "03_adaptive_kinship/outputs/medieval/validation.tsv")
    vienna_fd = read_tsv(REPO_ROOT / "07_evidence_calibration/outputs/first_degree.tsv")
    attr = read_tsv(REPO_ROOT / "07_evidence_calibration/outputs/attrition.tsv")
    atlas = read_tsv(jg_root / "medieval_jewish_kinship/outputs/stage2_atlas_ac_gt_bias_audit.tsv")

    def avg_rmse(rows, markers):
        sub = [r for r in rows if r["markers"] == markers]
        return mean(float(r["flat_rmse"]) for r in sub), mean(float(r["adaptive_rmse"]) for r in sub)

    cats = [
        ("Pacific\n(all)", *avg_rmse(pac_val, "all")),
        ("Pacific\n(TV)", *avg_rmse(pac_val, "tv")),
        ("Viking\n(all)", *avg_rmse(vik_val, "all")),
        ("Viking\n(TV)", *avg_rmse(vik_val, "tv")),
        ("Medieval\n(all)", *avg_rmse(med_val, "all")),
    ]

    fig, (axA, axB, axC) = plt.subplots(
        1, 3, figsize=(13.2, 4.35),
        gridspec_kw={"width_ratios": [1.14, 0.94, 1.00], "wspace": 0.29},
    )

    # Panel A: Held-out RMSE comparison
    x = np.arange(len(cats))
    w = 0.34
    flat_vals = [c[1] for c in cats]
    adap_vals = [c[2] for c in cats]

    axA.bar(x - w / 2, flat_vals, width=w, color="#94a3b8", edgecolor="white", lw=0.6,
            label="Flat baseline")
    axA.bar(x + w / 2, adap_vals, width=w, color="#1d4ed8", edgecolor="white", lw=0.6,
            label="Adaptive hierarchy")

    for i, (_, fv, av) in enumerate(cats):
        pct = 100.0 * (fv - av) / fv
        dx = 0.035 if abs(fv - av) < 0.002 else 0.0
        axA.text(i - w / 2 - dx, fv + 0.0015, f"{fv:.3f}", ha="center", va="bottom", fontsize=6.4, color="#475569")
        axA.text(i + w / 2 + dx, av + 0.0015, f"{av:.3f}", ha="center", va="bottom", fontsize=6.4, color="#1e3a8a", fontweight="bold")
        if pct >= 10:
            axA.text(i, max(fv, av) + 0.0082, f"\u2212{pct:.0f}%", ha="center", va="bottom",
                     fontsize=6.9, fontweight="bold", color="#b91c1c",
                     bbox=dict(boxstyle="round,pad=0.14", fc="#fef2f2", ec="#fecaca", lw=0.6))

    axA.set_xticks(x)
    axA.set_xticklabels([c[0] for c in cats], fontsize=7.3)
    axA.set_ylabel("Held-out chromosome RMSE")
    axA.set_ylim(0, 0.102)
    axA.grid(axis="y", ls=":", alpha=0.45)
    axA.set_axisbelow(True)
    axA.legend(frameon=False, loc="upper right", fontsize=6.9)
    axA.text(
        0.98, 0.77,
        "Guam\u2013Saipan (n = 3,375):\n"
        "  Flat: 3,375 / 3,375 flagged\n"
        "  Adaptive: 0 / 3,375 flagged\n"
        "Pacific controls: 93 / 128",
        transform=axA.transAxes, va="top", ha="right", fontsize=6.5, color="#1e293b",
        bbox=dict(boxstyle="round,pad=0.28", fc="#f8fafc", ec="#cbd5e1", lw=0.65),
    )
    axA.set_title("A. Hierarchical background error", loc="left", fontweight="bold", pad=8)

    # Panel B: Vienna Basin first-degree sparse-marker attrition
    v0 = [r for r in vienna_fd if r["panel"] == "V0"]
    labels_b = ["3k\u201320k\nSNPs", "20k\u2013100k\nSNPs", "\u2265100k\nSNPs"]
    stable_c = [int(r["stable"]) for r in v0]
    removed_c = [int(r["removed"]) for r in v0]
    flags_c = [int(r["flags"]) for r in v0]

    xb = np.arange(len(labels_b))
    axB.bar(xb, stable_c, width=0.52, color="#1d4ed8", edgecolor="white", lw=0.7,
            label="Stable (\u2265 11 / 20 draws)")
    axB.bar(xb, removed_c, width=0.52, bottom=stable_c, color="#dc2626", alpha=0.86, edgecolor="white", lw=0.7,
            label="Lost if mandatory")

    for i, (st, rm, fl) in enumerate(zip(stable_c, removed_c, flags_c)):
        axB.text(i, fl + 3.0, f"{st}/{fl}", ha="center", va="bottom",
                 fontsize=7.3, fontweight="bold", color="#0f172a")
        if st >= 18:
            axB.text(i, st / 2, str(st), ha="center", va="center", fontsize=7.4, color="white", fontweight="bold")
        if rm >= 14:
            axB.text(i, st + rm / 2, f"\u2212{rm}", ha="center", va="center", fontsize=7.4, color="white", fontweight="bold")

    v_all = next(r for r in attr if r["panel"] == "V0")
    s_all = next(r for r in attr if r["panel"] == "S0")
    axB.text(
        0.03, 0.96,
        f"Vienna all: {int(v_all['stable']):,}/{int(v_all['flags']):,} stable\n"
        f"  ({v_all['combined_removed']}/{v_all['removed']} lost = recorded kin)\n"
        f"Falbygden: {s_all['stable']}/{s_all['flags']} ({s_all['combined_removed']}/{s_all['removed']} kin)",
        transform=axB.transAxes, va="top", ha="left", fontsize=6.5, color="#1e293b",
        bbox=dict(boxstyle="round,pad=0.28", fc="#f8fafc", ec="#cbd5e1", lw=0.65),
    )

    axB.set_xticks(xb)
    axB.set_xticklabels(labels_b, fontsize=7.4)
    axB.set_ylabel("Flagged Vienna first-degree pairs")
    axB.set_ylim(0, 182)
    axB.grid(axis="y", ls=":", alpha=0.45)
    axB.set_axisbelow(True)
    axB.legend(frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.72), fontsize=6.8)
    axB.set_title("B. Sparse-marker attrition", loc="left", fontweight="bold", pad=8)

    # Panel C: AADR v66.p1 ATLAS G/C-over-A/T transversion skew
    grp_style = {
        "Norwich_ATLAS": ("#dc2626", "D", 42, "Norwich ATLAS .SG"),
        "Belgium_SG_Hit": ("#d97706", "s", 38, "Belgium ATLAS .SG"),
        "Erfurt_SG_Ctrl": ("#1d4ed8", "o", 30, "Erfurt .SG / capture"),
        "Erfurt_Cap_Ctrl": ("#1d4ed8", "o", 30, None),
        "Tarrega_Focal": ("#0f766e", "^", 34, "T\u00e0rrega & Roman .SG"),
        "Historical_Ctrl": ("#0f766e", "^", 34, None),
    }
    seen_lbl = set()
    for r in atlas:
        g = r["panel"]
        col, mk, sz, lbl = grp_style[g]
        use_lbl = lbl if (lbl and lbl not in seen_lbl) else None
        if use_lbl:
            seen_lbl.add(use_lbl)
        axC.scatter(float(r["P_C_at_AC"]) * 100, float(r["P_G_at_GT"]) * 100,
                    c=col, marker=mk, s=sz, edgecolors="white", lw=0.6, label=use_lbl, zorder=4)

    axC.axvline(50.0, color="#64748b", ls=":", lw=0.8)
    axC.axhline(50.0, color="#64748b", ls=":", lw=0.8)
    axC.plot([46, 72], [46, 72], color="#cbd5e1", ls="--", lw=0.85, zorder=1)
    axC.plot([46, 63], [63, 46], color="#b91c1c", ls="--", lw=0.85, alpha=0.70, zorder=2)

    ann_c = {
        "SB676.SG": (68.2, 69.67, (59.2, 70.1), "#991b1b"),
        "SB605.SG": (63.7, 63.84, (64.2, 60.5), "#991b1b"),
        "SB604.SG": (60.09, 60.55, (61.5, 57.3), "#991b1b"),
        "SB696.SG": (57.9, 64.02, (48.0, 65.8), "#991b1b"),
        "ST2814.SG": (57.12, 55.73, (59.2, 53.5), "#92400e"),
    }
    for gid, (px, py, (tx, ty), col) in ann_c.items():
        axC.annotate(
            gid, xy=(px, py), xytext=(tx, ty), fontsize=6.4, color=col, fontweight="bold",
            arrowprops=dict(arrowstyle="-", color=col, lw=0.6, alpha=0.8),
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85), zorder=6,
        )
    axC.text(46.5, 52.3, "Control means\n(48.6\u201351.7%)", fontsize=6.1, color="#1e3a8a")
    axC.set_xlabel("C share at A/C transversions (%)")
    axC.set_ylabel("G share at G/T transversions (%)")
    axC.set_xlim(46, 72)
    axC.set_ylim(46, 72.5)
    axC.grid(ls=":", alpha=0.35)
    axC.legend(frameon=False, loc="lower right", fontsize=6.4)
    axC.set_title("C. ATLAS G/C-over-A/T skew", loc="left", fontweight="bold", pad=8)

    fig.subplots_adjust(left=0.06, right=0.98, top=0.91, bottom=0.15)
    fig.savefig(FIG_DIR / "fig1_adaptive_screening_and_attrition.pdf", bbox_inches="tight")
    plt.close(fig)


def make_fig2() -> None:
    s10 = read_tsv(REPO_ROOT / "10_dated_networks/outputs/summary.tsv")
    s11_pac = read_tsv(REPO_ROOT / "11_collective_matching/outputs/summary.tsv")
    s11_val = read_tsv(REPO_ROOT / "11_collective_matching/validation/outputs/summary.tsv")

    fig, (axA, axB) = plt.subplots(
        1, 2, figsize=(12.2, 5.15),
        gridspec_kw={"width_ratios": [0.95, 1.25], "wspace": 0.56},
    )

    # Panel A: Hidden-link retrieval across search depth & date rule
    pooled = [r for r in s10 if r["source"] == "pooled"]
    jewish = [r for r in s10 if r["source"] == "jewish"]
    depth_labels = ["1", "2\n(default)", "3", "All"]
    xd = np.arange(len(depth_labels))

    p_rec = [int(r["recovered"]) for r in pooled]
    p_dir = [int(r["directed"]) for r in pooled]
    p_mat = [int(r["matched"]) for r in pooled]
    j_rec = [int(r["recovered"]) for r in jewish]

    axA.plot(xd, p_rec, "-o", color="#1d4ed8", lw=2.0, ms=6.2,
             label="Merged network, compatible dates (n = 180)")
    axA.plot(xd, p_dir, "--s", color="#d97706", lw=1.7, ms=5.6,
             label="Merged network, monotone mean dates (n = 180)")
    axA.plot(xd, p_mat, ":^", color="#64748b", lw=1.5, ms=5.5,
             label="Merged network, \u2265 4 cM interval localized (n = 180)")
    axA.plot(xd, j_rec, "-D", color="#dc2626", lw=1.7, ms=5.2, mfc="white", mew=1.4,
             label="Jewish sub-panel, compatible dates (n = 70)")

    for i in range(len(xd)):
        axA.text(xd[i], p_rec[i] + 4.0, str(p_rec[i]), ha="center", va="bottom",
                 fontsize=7.3, color="#1e3a8a", fontweight="bold")
        axA.text(xd[i], p_dir[i] - 7.0, str(p_dir[i]), ha="center", va="top",
                 fontsize=7.1, color="#92400e")
        axA.text(xd[i], j_rec[i] - 7.0, str(j_rec[i]), ha="center", va="top",
                 fontsize=7.1, color="#991b1b")
    axA.text(xd[2], p_mat[2] + 3.8, "87 (flat across depths)", ha="center", va="bottom",
             fontsize=6.9, color="#475569")

    axA.annotate(
        "\u221237 lost under\nmonotone means",
        xy=(1, p_dir[1]), xytext=(1.55, 130),
        fontsize=7.0, color="#92400e",
        arrowprops=dict(arrowstyle="->", color="#d97706", lw=0.9),
        bbox=dict(boxstyle="round,pad=0.18", fc="#fffbeb", ec="#fde68a", lw=0.6),
    )

    axA.set_xticks(xd)
    axA.set_xticklabels(depth_labels)
    axA.set_xlabel("Maximum intermediaries permitted")
    axA.set_ylabel("Hidden measured pairs suggested")
    axA.set_ylim(38, 178)
    axA.grid(axis="y", ls=":", alpha=0.45)
    axA.set_axisbelow(True)
    axA.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.48, -0.20), ncol=1, fontsize=7.0)
    axA.set_title("A. Hidden-link retrieval by depth and date rule", loc="left", fontweight="bold", pad=8)

    # Panel B: Family ranking across 7 panels (All markers vs TV, Max vs Best-Two)
    pac_all_max = next(r for r in s11_pac if r["kind"] == "two" and r["subset"] == "both_islands" and r["mode"] == "all" and r["rule"] == "maximum")
    pac_tv_max = next(r for r in s11_pac if r["kind"] == "two" and r["subset"] == "both_islands" and r["mode"] == "tv" and r["rule"] == "maximum")
    pac_tv_b2 = next(r for r in s11_pac if r["kind"] == "two" and r["subset"] == "both_islands" and r["mode"] == "tv" and r["rule"] == "best_two")

    panel_order = [
        ("Pacific (n = 95)", 95, int(pac_all_max["unique"]), int(pac_all_max["unique"]), int(pac_tv_max["unique"]), int(pac_tv_b2["unique"])),
    ]
    pretty = {
        "Cassidy": "Cassidy, Britain",
        "Furtwaengler": "Furtw\u00e4ngler, Switzerland",
        "Gretzinger": "Gretzinger, Britain",
        "Liu": "Liu, China",
        "Narasimhan": "Narasimhan, Russia",
        "Villalba-Mouco": "Villalba-Mouco, Spain",
    }
    for key, label in pretty.items():
        r_all = next(r for r in s11_val if r["kind"] == "pair" and r["scope"] == "panel" and r["mode"] == "all" and r["panel"] == key)
        r_tv = next(r for r in s11_val if r["kind"] == "pair" and r["scope"] == "panel" and r["mode"] == "tv" and r["panel"] == key)
        n = int(r_all["queries"])
        panel_order.append((
            f"{label} (n = {n})", n,
            int(r_all["maximum_unique"]), int(r_all["best_two_unique"]),
            int(r_tv["maximum_unique"]), int(r_tv["best_two_unique"]),
        ))

    y = np.arange(len(panel_order))[::-1]
    all_max_pct = [100.0 * p[2] / p[1] for p in panel_order]
    tv_max_pct = [100.0 * p[4] / p[1] for p in panel_order]
    tv_b2_pct = [100.0 * p[5] / p[1] for p in panel_order]

    h = 0.25
    axB.barh(y + h, all_max_pct, height=h, color="#93c5fd", edgecolor="#1d4ed8", lw=0.6,
             label="All SNPs (strongest & best-two tied: 240 / 243)")
    axB.barh(y, tv_max_pct, height=h, color="#1d4ed8", edgecolor="white", lw=0.5,
             label="Transversions: strongest match (162 / 243)")
    axB.barh(y - h, tv_b2_pct, height=h, color="#0f766e", edgecolor="white", lw=0.5,
             label="Transversions: best two distinct (165 / 243)")

    for yi, p in zip(y, panel_order):
        _, n, am, _, tm, tb = p
        diff_txt = f"{tm}/{n} \u2192 {tb}/{n} TV" if tb != tm else f"{tm}/{n} TV"
        right_x = max(100.0 * am / n, 100.0 * tb / n)
        axB.text(right_x + 2.0, yi, f"{am}/{n} all | {diff_txt}", va="center", ha="left",
                 fontsize=7.0, color="#0f172a")

    axB.axhline(len(panel_order) - 1.5, color="#94a3b8", ls="--", lw=0.8)
    axB.set_yticks(y)
    axB.set_yticklabels([p[0] for p in panel_order])
    axB.set_xlabel("Uniquely correct family choices (%)")
    axB.set_xlim(0, 152)
    axB.set_xticks([0, 25, 50, 75, 100])
    axB.grid(axis="x", ls=":", alpha=0.45)
    axB.set_axisbelow(True)
    axB.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.45, -0.20), ncol=1, fontsize=7.0)
    axB.set_title("B. Family ranking across Pacific and six external panels", loc="left", fontweight="bold", pad=8)

    fig.subplots_adjust(left=0.07, right=0.98, top=0.92, bottom=0.28)
    fig.savefig(FIG_DIR / "fig2_calendar_graphs_and_family_ranking.pdf", bbox_inches="tight")
    plt.close(fig)


def make_fig3(jg_root: Path) -> None:
    cont = {r["test"]: r for r in read_tsv(REPO_ROOT / "12_modern_network/outputs/continuity.tsv")}
    s14_dir = jg_root / "modern_placement/14_dual_carrier_placement/outputs"
    sens = {r["scenario"]: r for r in read_tsv(s14_dir / "sensitivity.tsv")}
    und = {(r["scenario"], r["minimum_cm"]): r for r in read_tsv(s14_dir / "undirected.tsv")}
    dip = read_tsv(s14_dir / "diploid.tsv")
    car = read_tsv(s14_dir / "carriers.tsv")

    fig = plt.figure(figsize=(10.8, 7.75))
    outer = gridspec.GridSpec(2, 1, height_ratios=[1.12, 1.0], hspace=0.34)
    axA = fig.add_subplot(outer[0])
    inner = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], width_ratios=[1.05, 1.0], wspace=0.14)
    axB = fig.add_subplot(inner[0])
    axC = fig.add_subplot(inner[1], sharey=axB)

    # Panel A: Fold-enrichment over matched-reassignment null (Single-hop vs Dual-carrier)
    rows_a = [
        ("Merged 507, compatible dates (participants)", int(cont["full_joint"]["observed"]), float(cont["full_joint"]["mean"]), float(cont["full_joint"]["upper_tail"]), "single"),
        ("Merged 507, post-Pacific local ref (participants)", int(cont["retained_joint"]["observed"]), float(cont["retained_joint"]["mean"]), float(cont["retained_joint"]["upper_tail"]), "single"),
        ("Jewish panel, monotone mean dates (participants)", int(cont["original_mean"]["observed"]), float(cont["original_mean"]["mean"]), float(cont["original_mean"]["upper_tail"]), "single"),
        ("Jewish panel, undirected full (participants)", int(und["full", "4"]["participants"]), float(und["full", "4"]["expected"]), float(und["full", "4"]["upper_tail"]), "single"),
        ("Jewish panel, undirected holdout I14903.AG (participants)", int(und["holdout_I14903", "4"]["participants"]), float(und["holdout_I14903", "4"]["expected"]), float(und["holdout_I14903", "4"]["upper_tail"]), "single"),
        ("Any-chromosome control (quartets)", int(sens["any_chrom_control"]["obs_trios"]), float(sens["any_chrom_control"]["null_trios_mean"]), float(sens["any_chrom_control"]["trios_p"]), "ctrl"),
        ("Any-chromosome control (10 cM bins)", int(sens["any_chrom_control"]["obs_loci"]), float(sens["any_chrom_control"]["null_loci_mean"]), float(sens["any_chrom_control"]["loci_p"]), "ctrl"),
        ("Merged post-Pacific, dual-carrier same-locus (participants)", int(cont["retained_both_direct"]["observed"]), float(cont["retained_both_direct"]["mean"]), float(cont["retained_both_direct"]["upper_tail"]), "dual"),
        ("Jewish dual-carrier same-locus \u22654 cM (loci)", int(sens["full_4cm"]["obs_loci"]), float(sens["full_4cm"]["null_loci_mean"]), float(sens["full_4cm"]["loci_p"]), "dual"),
        ("Jewish dual-carrier movable blocks only (loci)", int(sens["movable_4cm"]["obs_loci"]), float(sens["movable_4cm"]["null_loci_mean"]), float(sens["movable_4cm"]["loci_p"]), "dual"),
        ("Jewish dual-carrier holdout I14903.AG (loci)", int(sens["holdout_I14903_all"]["obs_loci"]), float(sens["holdout_I14903_all"]["null_loci_mean"]), float(sens["holdout_I14903_all"]["loci_p"]), "dual"),
        ("Jewish dual-carrier holdout I14903.AG, movable (loci)", int(sens["holdout_I14903_movable"]["obs_loci"]), float(sens["holdout_I14903_movable"]["null_loci_mean"]), float(sens["holdout_I14903_movable"]["loci_p"]), "dual"),
    ]

    ya = np.arange(len(rows_a))[::-1]
    colors = {"single": "#d97706", "ctrl": "#64748b", "dual": "#1d4ed8"}
    for yi, (lbl, obs, mn, pv, grp) in zip(ya, rows_a):
        ratio = obs / mn
        axA.barh(yi, ratio, height=0.60, color=colors[grp], alpha=0.88, edgecolor="white", lw=0.6)
        axA.text(ratio + 0.16, yi, f"{obs} vs. {mn:.2f} (p = {pv:.4f})", va="center", ha="left",
                 fontsize=7.4, color="#0f172a", fontweight="bold" if grp == "dual" else "normal")

    axA.axvline(1.0, color="#334155", ls="--", lw=0.9)
    axA.axhline(len(rows_a) - 5.5, color="#94a3b8", ls=":", lw=1.0)
    axA.axhline(len(rows_a) - 7.5, color="#94a3b8", ls=":", lw=1.0)
    axA.text(14.9, len(rows_a) - 1.3, "Single-hop placement\n(hub-sensitive)", ha="right", va="top",
             fontsize=7.8, color="#92400e", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.25", fc="#fffbeb", ec="#fde68a", lw=0.6))
    axA.text(14.9, 0.7, "Dual-carrier same-locus\n(4 individual holdouts)", ha="right", va="center",
             fontsize=7.8, color="#1e3a8a", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.25", fc="#eff6ff", ec="#bfdbfe", lw=0.6))

    axA.set_yticks(ya)
    axA.set_yticklabels([r[0] for r in rows_a], fontsize=7.8)
    axA.set_xlabel("Observed / matched-reassignment mean across 9,999 draws")
    axA.set_xlim(0, 15.2)
    axA.grid(axis="x", ls=":", alpha=0.45)
    axA.set_axisbelow(True)
    axA.set_title("A. Single-hop placement versus dual-carrier same-locus concordance", loc="left", fontweight="bold", pad=8)

    # Panel B & C: 9 concordant loci (zero-conflict core + diploid 1-copy LLR)
    loci = []
    for c in car:
        ch, s0, s1, ma, mb = int(c["chrom"]), c["cm_start"], c["cm_end"], c["medieval_a"], c["medieval_b"]
        sub = [d for d in dip if int(d["chrom"]) == ch and d["cm_start"] == s0 and d["cm_end"] == s1]
        span = float(s1) - float(s0)
        clean = min(float(d["longest_zero_conflict_cm"]) for d in sub)
        llr_all = mean(float(d["llr_1v2"]) for d in sub)
        llr_tv = mean(float(d["tv_llr_1v2"]) for d in sub)
        c4_max = max(int(d["c4_conflicts"]) for d in sub)
        short_pair = f"{ma.split('.')[0]} \u00d7 {mb.split('.')[0]}"
        lbl = f"chr{ch}:{float(s0):.0f}\u2013{float(s1):.0f} cM ({short_pair})"
        loci.append((lbl, span, clean, llr_all, llr_tv, int(c["bray_zero_conflict"]), len(sub), c4_max))

    yb = np.arange(len(loci))[::-1]
    # Panel B: Zero-conflict core vs total overlap span (cM)
    axB.barh(yb, [l[1] for l in loci], height=0.58, color="#fca5a5", edgecolor="white", lw=0.5,
             label="Remaining span")
    axB.barh(yb, [l[2] for l in loci], height=0.58, color="#1d4ed8", edgecolor="white", lw=0.5,
             label="Unbroken zero-conflict core")

    for yi, loc in zip(yb, loci):
        _, span, cln, _, _, br0, _, c4m = loc
        if span - cln < 0.15:
            tag = f"{cln:.1f} cM ({br0}/467 Bray)"
        else:
            tag = f"{cln:.1f} / {span:.1f} cM ({br0}/467)"
        axB.text(span + 0.30, yi, tag, va="center", ha="left", fontsize=7.0, color="#0f172a")

    axB.set_yticks(yb)
    axB.set_yticklabels([l[0] for l in loci], fontsize=7.6)
    axB.set_xlabel("Diploid zero-conflict core and overlap span (cM)")
    axB.set_xlim(0, 21.2)
    axB.set_xticks([0, 4, 8, 12])
    axB.grid(axis="x", ls=":", alpha=0.45)
    axB.set_axisbelow(True)
    axB.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.45, -0.18), ncol=2, fontsize=6.9)
    axB.set_title("B. Zero-conflict cores and Bray carrier counts", loc="left", fontweight="bold", pad=8)

    # Panel C: All-site and TV LLR_1v2 (1-copy vs 2-copy)
    axC.barh(yb + 0.17, [l[3] for l in loci], height=0.31, color="#1d4ed8", edgecolor="white", lw=0.5,
             label="All SNPs LLR (1-copy vs. 2-copy)")
    tv_vals = [l[4] for l in loci]
    tv_cols = ["#0f766e" if v > 0 else "#dc2626" for v in tv_vals]
    axC.barh(yb - 0.17, tv_vals, height=0.31, color=tv_cols, edgecolor="white", lw=0.5,
             label="Transversions LLR (8 / 9 positive)")

    for yi, loc in zip(yb, loci):
        llr_a, llr_t = loc[3], loc[4]
        axC.text(llr_a + 3.2, yi + 0.17, f"+{llr_a:.1f}", va="center", ha="left", fontsize=6.9, color="#1e3a8a")
        tx = max(llr_t, 0.0) + 3.2
        t_str = f"+{llr_t:.1f}" if llr_t >= 0 else f"{llr_t:.2f} (16 TV)"
        axC.text(tx, yi - 0.17, t_str, va="center", ha="left", fontsize=6.9,
                 color="#0f766e" if llr_t > 0 else "#b91c1c", fontweight="bold" if llr_t <= 0 else "normal")

    axC.axvline(0.0, color="#334155", lw=0.8)
    plt.setp(axC.get_yticklabels(), visible=False)
    axC.set_xlabel("Diploid single-copy vs. opposite-copy LLR")
    axC.set_xlim(-12, 215)
    axC.grid(axis="x", ls=":", alpha=0.45)
    axC.set_axisbelow(True)
    axC.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.45, -0.18), ncol=1, fontsize=6.9)
    axC.set_title("C. Diploid 1-copy versus 2-copy likelihoods", loc="left", fontweight="bold", pad=8)

    fig.subplots_adjust(left=0.30, right=0.98, top=0.95, bottom=0.14)
    fig.savefig(FIG_DIR / "fig3_modern_placement_and_diploid_loci.pdf", bbox_inches="tight")
    plt.close(fig)


def make_fig4() -> None:
    rec_g = read_tsv(REPO_ROOT / "08_joint_pedigrees/outputs/recovery.tsv")
    rec_m = read_tsv(REPO_ROOT / "08_joint_pedigrees/moedling/outputs/recovery.tsv")
    abaco = read_tsv(REPO_ROOT / "05_americas/abaco/outputs/trio.tsv")

    fig, (axA, axB) = plt.subplots(
        1, 2, figsize=(11.8, 4.55),
        gridspec_kw={"width_ratios": [1.08, 1.0], "wspace": 0.36},
    )

    # Panel A: Trio identifiability across generations
    gens = [2, 4, 6, 8]
    def extract(rows, truth, view, col):
        return [int(next(r for r in rows if r["steps"] == str(s) and r["truth"] == truth and r["pct"] == "100" and r["view"] == view)[col]) for s in (1, 2, 3, 4)]

    g_j_des = extract(rec_g, "descent", "joint", "descent")
    g_d_des = extract(rec_g, "descent", "direct", "descent")
    m_j_des = extract(rec_m, "descent", "joint", "descent")
    m_d_des = extract(rec_m, "descent", "direct", "descent")
    g_j_err = extract(rec_g, "separate", "joint", "descent")
    m_j_err = extract(rec_m, "separate", "joint", "descent")
    masked_des = extract(rec_g, "descent", "arms", "descent")

    axA.plot(gens, g_j_des, "-o", color="#1d4ed8", lw=2.0, ms=5.8, label="Guam map: joint 3-person (true descent)")
    axA.plot(gens, g_d_des, "--o", color="#60a5fa", lw=1.4, ms=4.8, mfc="white", label="Guam map: endpoints only (true descent)")
    axA.plot(gens, m_j_des, "-s", color="#0f766e", lw=1.9, ms=5.4, label="M\u00f6dling map: joint 3-person (true descent)")
    axA.plot(gens, m_d_des, "--s", color="#5eead4", lw=1.4, ms=4.6, mfc="white", label="M\u00f6dling map: endpoints only (true descent)")
    axA.plot(gens, g_j_err, ":^", color="#dc2626", lw=1.6, ms=5.2, label="Separate lines misclassified (Guam / M\u00f6dling)")
    axA.plot(gens, m_j_err, ":v", color="#ea580c", lw=1.4, ms=4.8)
    axA.plot(gens, masked_des, "-", color="#64748b", lw=1.6, alpha=0.85, label="Masked arms view (no shared A\u2013C sites: 0 / 64)")

    axA.annotate(
        "Masked view: 832 / 832 simulated trios tied\n(descent and separate lines have identical likelihood)",
        xy=(4.8, 0.8), xytext=(2.2, 16.5),
        fontsize=6.9, color="#334155",
        arrowprops=dict(arrowstyle="->", color="#64748b", lw=0.9),
        bbox=dict(boxstyle="round,pad=0.25", fc="#f8fafc", ec="#cbd5e1", lw=0.7),
    )

    axA.set_xticks(gens)
    axA.set_xticklabels(["2\n(1+1)", "4\n(2+2)", "6\n(3+3)", "8\n(4+4)"])
    axA.set_xlabel("Generations between endpoints A and C (steps per arm)")
    axA.set_ylabel("Trials favoring descent out of 64")
    axA.set_ylim(-4, 70)
    axA.grid(axis="y", ls=":", alpha=0.45)
    axA.set_axisbelow(True)
    axA.legend(frameon=False, loc="lower left", bbox_to_anchor=(0.0, 0.36), fontsize=6.6)
    axA.set_title("A. Three-person pedigree identifiability", loc="left", fontweight="bold", pad=8)

    # Panel B: Abaco chr 7 opposite-copy vs single-copy log-likelihoods
    targets = [r for r in abaco if r["region"] == "target"]
    labels_b = []
    diff_vals, comm_vals, ab_vals = [], [], []
    pretty_ref = {"islands": "Caribbean", "Bahamas": "Bahamas"}
    pretty_mk = {"all": "all SNPs", "tv": "transversions"}
    for r in targets:
        labels_b.append(f"{pretty_ref[r['ref']]}\n{pretty_mk[r['markers']]} ({r['sites']})")
        diff_vals.append(float(r["different"]))
        comm_vals.append(float(r["common"]))
        ab_vals.append(float(r["AB"]))

    yb = np.arange(len(targets))[::-1]
    hb = 0.25
    axB.barh(yb + hb, diff_vals, height=hb, color="#dc2626", edgecolor="white", lw=0.5,
             label="Different copies in middle burial (I14875)")
    axB.barh(yb, comm_vals, height=hb, color="#1d4ed8", edgecolor="white", lw=0.5,
             label="One common copy across all three")
    axB.barh(yb - hb, ab_vals, height=hb, color="#64748b", edgecolor="white", lw=0.5,
             label="Single cave pair only (I13320 \u00d7 I14875)")

    for yi, dv, cv, av in zip(yb, diff_vals, comm_vals, ab_vals):
        axB.text(dv + 1.0, yi + hb, f"+{dv:.2f}", va="center", ha="left", fontsize=6.9, color="#991b1b", fontweight="bold")
        cx = max(cv, 0.0) + 1.1
        axB.text(cx, yi, f"{cv:+.2f}", va="center", ha="left", fontsize=6.9, color="#1e3a8a")
        axB.text(av + 1.0, yi - hb, f"+{av:.2f}", va="center", ha="left", fontsize=6.9, color="#334155")

    axB.axvline(0.0, color="#334155", lw=0.8)
    axB.set_yticks(yb)
    axB.set_yticklabels(labels_b, fontsize=7.6)
    axB.set_xlabel("Summed log-likelihood relative to independent draws")
    axB.set_xlim(-3, 66)
    axB.grid(axis="x", ls=":", alpha=0.45)
    axB.set_axisbelow(True)
    axB.legend(frameon=False, loc="lower right", fontsize=6.8)
    axB.set_title("B. Opposite-copy preference on Abaco chr 7", loc="left", fontweight="bold", pad=8)

    fig.subplots_adjust(left=0.07, right=0.98, top=0.91, bottom=0.14)
    fig.savefig(FIG_DIR / "fig4_trio_identifiability_and_copy_resolution.pdf", bbox_inches="tight")
    plt.close(fig)


def make_fig5(jg_root: Path) -> None:
    cal_t = read_tsv(REPO_ROOT / "06_kinship_benchmark/outputs/calibration_times.tsv")
    plk_t = read_tsv(REPO_ROOT / "06_kinship_benchmark/outputs/plink_times.tsv")
    cnt_s = read_tsv(jg_root / "acceleration/04_reuse/outputs/count_summary.tsv")
    rep_s = read_tsv(jg_root / "acceleration/04_reuse/outputs/summary.tsv")

    fig = plt.figure(figsize=(11.8, 6.95))
    outer = gridspec.GridSpec(2, 1, height_ratios=[1.05, 0.92], hspace=0.40)
    top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], width_ratios=[1.15, 1.0], wspace=0.32)
    axA = fig.add_subplot(top[0])
    axB = fig.add_subplot(top[1])
    axC = fig.add_subplot(outer[1])

    # Panel A: 256-person runtime and memory scaling (Study 6)
    c256 = {r["stage"]: r for r in cal_t if r["people"] == "256"}
    p256 = {r["stage"]: r for r in plk_t if r["people"] == "256"}
    read_wall = float(c256["convert"]["wall_s"]) + float(c256["read"]["wall_s"])
    read_gib = float(c256["read"]["peak_group_bytes"]) / (1024**3)
    plink_seg_wall = (
        float(p256["plink_convert"]["wall_s"])
        + float(p256["plink_distance"]["wall_s"])
        + float(p256["plink_top_stable"]["wall_s"])
    )
    plink_seg_gib = max(
        float(p256[k]["peak_group_bytes"]) for k in ("plink_convert", "plink_distance", "plink_top_stable")
    ) / (1024**3)
    adap_top25_wall = float(p256["adaptive_top_stable"]["wall_s"])
    adap_top25_gib = float(p256["adaptive_top_stable"]["peak_group_bytes"]) / (1024**3)

    rows_a = [
        ("Adaptive genome-wide flag", float(c256["native"]["wall_s"]), float(c256["native"]["peak_group_bytes"]) / (1024**3), "#1d4ed8"),
        ("Adaptive top-25 + segments (20/25)", adap_top25_wall, adap_top25_gib, "#2563eb"),
        ("PLINK top-25 + conversion (12/25)", plink_seg_wall, plink_seg_gib, "#64748b"),
        ("Adaptive wider routing (1,385 pairs)", float(c256["wide"]["wall_s"]), float(c256["wide"]["peak_group_bytes"]) / (1024**3), "#0f766e"),
        ("Adaptive exhaustive scan (30,406 pairs)", float(c256["sweep"]["wall_s"]), float(c256["sweep"]["peak_group_bytes"]) / (1024**3), "#d97706"),
        ("READv2 v2.01 (with conversion)", read_wall, read_gib, "#dc2626"),
    ]
    ya = np.arange(len(rows_a))[::-1]
    axA.barh(ya, [r[1] for r in rows_a], height=0.58, color=[r[3] for r in rows_a], edgecolor="white", lw=0.6)
    axA.set_xscale("log")
    for yi, (_, ws, gib, _) in zip(ya, rows_a):
        axA.text(ws * 1.15, yi, f"{ws:.1f} s ({gib:.2f} GiB)", va="center", ha="left",
                 fontsize=7.2, color="#0f172a", fontweight="bold" if ws > 200 or ws < 8 else "normal")
    axA.set_yticks(ya)
    axA.set_yticklabels([r[0] for r in rows_a], fontsize=7.5)
    axA.set_xlabel("Elapsed wall time on 256-person panel (seconds, log scale)")
    axA.set_xlim(1.0, 5800)
    axA.grid(axis="x", ls=":", alpha=0.45)
    axA.set_axisbelow(True)
    axA.set_title("A. Screening runtime and peak memory (32,640 pairs)", loc="left", fontweight="bold", pad=8)

    # Panel B: Non-LLM exact INT8->INT32 matrix counting (CPU vs Radeon vs NPU)
    def get_ms(pairs, method):
        return float(next(r for r in cnt_s if r["run"] == "fixed" and r["pairs"] == str(pairs) and r["method"] == method)["median_ms"])

    pair_sizes = [128000, 512000]
    cpu_ms = [get_ms(p, "cpu_fixed") for p in pair_sizes]
    gpu_ms = [get_ms(p, "gpu_fixed") for p in pair_sizes]
    npu_ms = [get_ms(p, "npu_fixed") for p in pair_sizes]

    xb = np.arange(len(pair_sizes))
    wb = 0.22
    gap = 0.25
    axB.bar(xb - gap, cpu_ms, width=wb, color="#94a3b8", edgecolor="white", lw=0.6, label="Single CPU worker (fixed ref)")
    axB.bar(xb, gpu_ms, width=wb, color="#1d4ed8", edgecolor="white", lw=0.6, label="Radeon 8060S GPU (hipBLAS)")
    axB.bar(xb + gap, npu_ms, width=wb, color="#0f766e", edgecolor="white", lw=0.6, label="RyzenAI-npu5 NPU (INT8\u219232)")

    for i in range(len(pair_sizes)):
        axB.text(xb[i] - gap, cpu_ms[i] + 2.5, f"{cpu_ms[i]:.1f}\nms", ha="center", va="bottom", fontsize=6.8, color="#334155")
        axB.text(xb[i] - 0.02, gpu_ms[i] + 2.5, f"{gpu_ms[i]:.2f}\n({cpu_ms[i]/gpu_ms[i]:.1f}\u00d7)", ha="center", va="bottom", fontsize=6.6, color="#1e3a8a", fontweight="bold")
        axB.text(xb[i] + gap + 0.03, npu_ms[i] + 2.5, f"{npu_ms[i]:.2f}\n({cpu_ms[i]/npu_ms[i]:.1f}\u00d7)", ha="center", va="bottom", fontsize=6.6, color="#0f766e", fontweight="bold")

    axB.text(
        0.03, 0.96,
        "All-chromosome NPU audit (22 autosomes \u00d7 2 panels):\n"
        "  130,658,000 pair-by-panel checks: 0 discrepancies vs. CPU",
        transform=axB.transAxes, va="top", ha="left", fontsize=6.8, color="#1e293b",
        bbox=dict(boxstyle="round,pad=0.28", fc="#f0fdfa", ec="#99f6e4", lw=0.7),
    )
    axB.set_xticks(xb)
    axB.set_xticklabels(["128,000 pairs\n(256 \u00d7 500, chr 22)", "512,000 pairs\n(1,024 \u00d7 500, chr 22)"])
    axB.set_ylabel("Six-run median elapsed time (ms)")
    axB.set_ylim(0, 182)
    axB.grid(axis="y", ls=":", alpha=0.45)
    axB.set_axisbelow(True)
    axB.legend(frameon=False, loc="upper left", bbox_to_anchor=(0.01, 0.77), fontsize=6.5)
    axB.set_title("B. Exact integer genotype counting on CPU, GPU, and NPU", loc="left", fontweight="bold", pad=8)

    # Panel C: Full 22-chromosome medieval replay breakdown (CPU, NPU, Radeon, Compact Cache)
    by_m = {r["method"]: r for r in rep_s}
    rows_c = [
        ("CPU control (loaded host, ~12 logical CPUs busy)", by_m["cpu_busy"]),
        ("CPU + AMD RyzenAI-npu5 NPU (\u221259.6% calibration, \u221225.1% total)", by_m["npu"]),
        ("CPU + AMD Radeon 8060S GPU (\u221271.9% calibration, \u221232.7% total)", by_m["radeon"]),
        ("Compact 843-window cache, +78 new pairs (17.1\u00d7 faster)", by_m["compact"]),
        ("Compact cache repeat, 0 new pairs (23.0\u00d7 faster)", by_m["compact_repeat"]),
    ]
    yc = np.arange(len(rows_c))[::-1]
    cal_v = [float(r[1]["calibration_s"]) for r in rows_c]
    pair_v = [float(r[1]["pairs_s"]) for r in rows_c]
    rem_v = [float(r[1]["remaining_s"]) for r in rows_c]
    tot_v = [float(r[1]["elapsed_s"]) for r in rows_c]

    axC.barh(yc, cal_v, height=0.58, color="#0f766e", edgecolor="white", lw=0.5, label="22-chromosome calibration")
    axC.barh(yc, pair_v, left=cal_v, height=0.58, color="#1d4ed8", edgecolor="white", lw=0.5, label="Window pair scoring")
    axC.barh(yc, rem_v, left=[a + b for a, b in zip(cal_v, pair_v)], height=0.58, color="#94a3b8", edgecolor="white", lw=0.5, label="Audits & table output")

    for yi, tv, cv in zip(yc, tot_v, cal_v):
        extra = f" (calibration {cv:.1f} s; 33/33 tables exact)" if cv > 1.0 else " (33/33 tables byte-exact)"
        axC.text(tv + 1.5, yi, f"{tv:.1f} s{extra}", va="center", ha="left",
                 fontsize=7.3, color="#0f172a", fontweight="bold" if tv < 90 else "normal")

    axC.set_yticks(yc)
    axC.set_yticklabels([r[0] for r in rows_c], fontsize=7.6)
    axC.set_xlabel("Complete 22-chromosome replay elapsed time (seconds)")
    axC.set_xlim(0, 168)
    axC.grid(axis="x", ls=":", alpha=0.45)
    axC.set_axisbelow(True)
    axC.legend(frameon=False, loc="lower right", ncol=3, fontsize=7.2)
    axC.set_title("C. End-to-end 22-chromosome replay: NPU, GPU, and incremental window caching", loc="left", fontweight="bold", pad=8)

    fig.subplots_adjust(left=0.31, right=0.98, top=0.94, bottom=0.08)
    fig.savefig(FIG_DIR / "fig5_forensic_qc_and_npu_acceleration.pdf", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--jewish-genetics",
        type=Path,
        default=REPO_ROOT.parent / "jewish-genetics",
        help="Path to sibling jewish-genetics checkout holding Study 14 outputs",
    )
    args = parser.parse_args()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    set_style()
    make_fig1(args.jewish_genetics)
    make_fig2()
    make_fig3(args.jewish_genetics)
    make_fig4()
    make_fig5(args.jewish_genetics)
    print(f"Wrote 5 vector PDF figures to {FIG_DIR}")


if __name__ == "__main__":
    main()
