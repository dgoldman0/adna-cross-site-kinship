#!/usr/bin/env python3
"""Generate publication-ready summary figure for Study 71 (West Eurasian Ancient Roots)."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"
DISP_PATH = ROOT / "03_stage2_verification" / "outputs" / "final_disposition.tsv"

# Per-chromosome TV mismatch ratios for NEO587.SG x NEO932.SG (from local_whg_w_europe peers)
NEO_CHR_RTV = [
    (1, 0.6612, True), (2, 0.9341, False), (3, 0.9590, False), (4, 0.8231, True),
    (5, 0.9752, False), (6, 0.9915, False), (7, 0.7323, True), (8, 0.9904, False),
    (9, 0.9488, False), (10, 0.8659, False), (11, 0.9539, False), (12, 0.8248, True),
    (13, 0.6998, True), (14, 0.8393, False), (15, 1.0243, False), (16, 0.9365, False),
    (17, 0.9556, False), (18, 0.9642, False), (19, 0.9947, False), (20, 0.7557, True),
    (21, 0.8469, False), (22, 0.9895, False),
]


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    with DISP_PATH.open(encoding="utf-8", newline="") as f:
        disp = list(csv.DictReader(f, delimiter="\t"))

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig = plt.figure(figsize=(14.5, 5.2), dpi=220)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.25, 1.15], wspace=0.32)

    # Panel A: Deep-time (>=7.5 ka) AADR v66.p1 Pass >=20k coverage before vs after Study 71
    ax1 = fig.add_subplot(gs[0, 0])
    eras = ["Initial/Early UP\n(30–50 ka)", "Mid/LGM UP\n(15–30 ka)", "Late Glacial /\nEpipaleo (10–15 ka)", "Early Holocene /\nMeso/PPN (7.5–10 ka)"]
    totals = np.array([36, 27, 120, 586], dtype=float)
    before = np.array([5, 8, 57, 234], dtype=float)
    # Exact unique AADR Master IDs represented (excl. 3 collapsed duplicates & 4 non-West-Eurasian rows)
    after = np.array([36, 26, 118, 581], dtype=float)
    pct_before = 100.0 * before / totals
    pct_after = 100.0 * after / totals

    y = np.arange(len(eras))
    h = 0.34
    ax1.barh(y + h / 2, pct_before, height=h, color="#9aa7b8", label="Before Study 71 (43 panels)")
    ax1.barh(y - h / 2, pct_after, height=h, color="#1f6f8b", label="After Study 71 (45 panels)")
    for i in range(len(eras)):
        ax1.text(pct_before[i] + 1.8, y[i] + h / 2, f"{int(before[i])}/{int(totals[i])} ({pct_before[i]:.1f}%)", va="center", fontsize=7.8, color="#4a5568")
        ax1.text(min(pct_after[i] - 2.0, 96.0), y[i] - h / 2, f"{int(after[i])}/{int(totals[i])} ({pct_after[i]:.1f}%)", va="center", ha="right", fontsize=7.8, color="white", fontweight="bold")
    ax1.set_yticks(y)
    ax1.set_yticklabels(eras, fontsize=8.5)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 118)
    ax1.set_ylim(3.75, -0.65)
    ax1.set_xlabel("AADR v66.p1 Pass (>=20k SNPs) Coverage (%)")
    ax1.set_title("A. Deep-Time Ancient-Root Coverage", fontweight="bold", loc="left", pad=22)
    ax1.legend(loc="upper left", bbox_to_anchor=(0.0, 1.07), ncol=1, frameon=False, fontsize=7.6)

    # Panel B: Global vs Local-Peer Stage-2 4-way >=12 cM scatter
    ax2 = fig.add_subplot(gs[0, 1])
    cat_style = {
        "promoted_evidence_layer": ("#1b7837", "o", 52, "Promoted (n=13)"),
        "collapsed_under_local_peers": ("#d95f02", "x", 36, "Collapsed on local peers (n=21)"),
        "excluded_small_deme_up_or_bottleneck": ("#7570b3", "^", 38, "Small-deme UP / island excl. (n=17)"),
        "caveated_lead_withheld": ("#e6ab02", "s", 34, "Caveated Meso lead (n=6)"),
    }
    for cat, (col, mk, sz, lbl) in cat_style.items():
        sub = [r for r in disp if r["disposition"] == cat]
        xs = [float(r["global_4way_12cm"]) for r in sub]
        ys = [float(r["local_4way_12cm"]) for r in sub]
        ax2.scatter(xs, ys, c=col, marker=mk, s=sz, label=lbl, alpha=0.88, edgecolors="white" if mk != "x" else None, linewidths=0.5 if mk != "x" else 1.2, zorder=4 if cat == "promoted_evidence_layer" else 3)

    ax2.plot([0, 3600], [0, 3600], "--", color="#cbd5e0", lw=1.0, zorder=1)
    ann_specs = {
        ("I5236.SG", "I5241.AG.BY"): ("Padina (10–11 ka)", (-88, -32)),
        ("RNI081.AG", "RNI085.AG"): ("Ranis 1st-deg\n(45.9 ka)", (10, 6)),
        ("I5876.AG", "ukr102_d.SG"): ("Deriivka (x-panel)", (10, -14)),
        ("I0744.AG", "I1097.AG"): ("Barcın", (10, -10)),
        ("hoe002.SG", "hoe003.SG"): ("Hoëdic", (-56, 8)),
        ("NEO587.SG", "NEO932.SG"): ("Kongemose–\nTudse Hage", (10, -4)),
        ("I4914.SG", "I5402.AG"): ("Hajdučka V.", (10, -12)),
        ("MA1863.SG", "UZZ5054.AG"): ("Sicily bottleneck", (-92, 12)),
        ("Sunghir2.SG", "Sunghir3.SG"): ("Sunghir (UP)", (10, 6)),
    }
    for r in disp:
        pk = (r["a"], r["b"])
        if pk in ann_specs:
            txt, (dx, dy) = ann_specs[pk]
            ax2.annotate(
                txt,
                (float(r["global_4way_12cm"]), float(r["local_4way_12cm"])),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=7.5,
                color="#1a202c",
                arrowprops=dict(arrowstyle="-", color="#a0aec0", lw=0.6),
            )
    ax2.set_xlim(-120, 3700)
    ax2.set_ylim(-140, 3480)
    ax2.set_xlabel("Global 45-Panel 4-Way IBD >=12 cM (cM)")
    ax2.set_ylabel("Ancestry-Matched Local-Peer 4-Way >=12 cM (cM)")
    ax2.set_title("B. Stage-2 Local-Peer Calibration (121 Pairs)", fontweight="bold", loc="left", pad=22)
    ax2.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#e2e8f0", framealpha=0.92, fontsize=7.4)

    # Panel C: Per-chromosome TV mismatch ratio for Kongemose x Tudse Hage (42.4 km)
    ax3 = fig.add_subplot(gs[0, 2])
    chrs = [c for c, _, _ in NEO_CHR_RTV]
    rtvs = [v for _, v, _ in NEO_CHR_RTV]
    cols = ["#1b7837" if hit else "#cbd5e0" for _, _, hit in NEO_CHR_RTV]
    ax3.bar(chrs, rtvs, color=cols, edgecolor="#2d3748", linewidth=0.45)
    ax3.axhline(1.0, color="#4a5568", linestyle="--", lw=1.0, label="Local Danish/WHG peer baseline (1.00)")
    ax3.axhline(0.75, color="#1b7837", linestyle=":", lw=1.0, label="Expected IBD1 ratio (~0.75)")
    ax3.set_xticks([1, 4, 7, 10, 13, 16, 19, 22])
    ax3.set_ylim(0.45, 1.14)
    ax3.set_xlabel("Autosome")
    ax3.set_ylabel("Transversion Mismatch Ratio (obs / peer exp)")
    ax3.set_title("C. Kongemose ↔ Tudse Hage (42.4 km, 7.6 ka)", fontweight="bold", loc="left", pad=22)
    ax3.legend(loc="upper left", bbox_to_anchor=(0.0, 1.07), ncol=1, frameon=False, fontsize=7.5)
    ax3.text(
        0.03, 0.04,
        "Green = 6 balanced zero-null >=12 cM tracts\n(670.8 cM, 6/6 sub, 0/135 null; unshared chr = 0.94–1.02)",
        transform=ax3.transAxes, fontsize=7.3, color="#1b7837",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#cbd5e0", alpha=0.94),
    )

    fig.suptitle("Study 71 — West Eurasian Ancient Roots: Coverage, Local-Peer Calibration, and Cross-Site Mesolithic Bridge", fontsize=11.5, fontweight="bold", y=1.06)
    fig.savefig(FIG_DIR / "study71_west_eurasian_roots_summary.png", bbox_inches="tight", dpi=220)
    fig.savefig(FIG_DIR / "study71_west_eurasian_roots_summary.pdf", bbox_inches="tight")
    print(f"Wrote {FIG_DIR / 'study71_west_eurasian_roots_summary.png'} and .pdf")


if __name__ == "__main__":
    main()
