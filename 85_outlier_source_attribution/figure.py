#!/usr/bin/env python3
"""Generate publication-quality 4-panel summary figure for Study 85."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures" / "outlier_attribution.png"

NOISES = ["clean", "err_0.5%", "err_1.0%", "err_2.0%", "batch_0.5%"]
NOISE_LABELS = ["Clean", "0.5% err", "1.0% err", "2.0% err", "0.5% batch"]


def read_tsv(name: str) -> list[dict[str, str]]:
    with (OUT / f"{name}.tsv").open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    m1 = {(r["alpha"], r["noise"], r["method"]): r for r in read_tsv("m1_genomewide")}
    m2 = {(r["alpha"], r["noise"], r["method"]): r for r in read_tsv("m2_single_locus")}
    m2d = {(r["alpha"], r["noise"], r["method"]): r for r in read_tsv("m2_tract_decomp")}
    m3o = {(r["cohort"], r["method"]): r for r in read_tsv("m3_real_outliers")}
    m3u = {(r["panel_group"], r["cf_band"], r["udg_group"], r["metric"]): r for r in read_tsv("m3_udg_audit")}

    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 7.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.2), dpi=220)
    x = np.arange(len(NOISES))

    # --- Panel A: Module 1 blind genome-wide n=1 source attribution (alpha=10%) ---
    ax = axes[0, 0]
    series_a = [
        ("Common_plus_AllRare", "Common + AllRare", "#1b365d", "-", "o", 2.2),
        ("CommonTV", "CommonTV (73.5k)", "#3b7ea1", "-", "s", 1.9),
        ("AllRare_ora", "AllRare oracle ε (65.5k)", "#008080", "-", "^", 2.1),
        ("AllRare_nom", "AllRare nom e=0.5%", "#008080", "--", "^", 1.5),
        ("AtlasRare_nom", "AtlasRare clusters (3,131)", "#d95f02", "-", "D", 2.0),
        ("CatReg_nom", "CatReg clusters (829)", "#c0392b", "-", "v", 1.8),
        ("CatReg_Hard2_nom", "CatReg Hard≥2 (241)", "#7b3294", ":", "P", 1.8),
    ]
    for key, lbl, col, ls, mk, lw in series_a:
        y = [100.0 * float(m1[("0.10", n, key)]["joint_top1"]) for n in NOISES]
        ax.plot(x, y, label=lbl, color=col, linestyle=ls, marker=mk, linewidth=lw, markersize=5.5)
    ax.axhline(100.0 / 11.0, color="#666666", linestyle=":", linewidth=1.0, zorder=0)
    ax.text(4.35, 100.0 / 11.0 + 0.8, "Chance (1/11)", ha="right", va="bottom", fontsize=7.5, color="#555555")
    ax.set_xticks(x)
    ax.set_xticklabels(NOISE_LABELS)
    ax.set_ylim(0, 51)
    ax.set_ylabel("Joint detection + Top-1 accuracy (%)")
    ax.set_title("A. Blind genome-wide n = 1 attribution (α = 10%, FPR ≤ 5%)", fontweight="bold", loc="left")
    ax.grid(axis="y", alpha=0.25, linewidth=0.7)
    ax.legend(loc="upper center", ncol=2, frameon=True, facecolor="white", framealpha=0.95, edgecolor="#dddddd", fontsize=7.6)

    # --- Panel B: Module 2 single-locus (< 1 cM) AUPRC across error ladder (alpha=10%) ---
    ax = axes[0, 1]
    series_b = [
        ("CatReg_Hard2_nom", "CatReg Hard≥2 (241)", "#7b3294", "-", "P", 2.3),
        ("CatReg_nom", "CatReg clusters (829)", "#c0392b", "-", "v", 1.9),
        ("AtlasRare_nom", "AtlasRare clusters (3,131)", "#d95f02", "-", "D", 1.9),
        ("AllRare_SNP_ora", "AllRare SNP oracle ε", "#008080", "-", "^", 2.1),
        ("AllRare_Win0.5cM", "AllRare 0.5 cM window", "#2ca25f", "--", "o", 1.7),
        ("CommonTV_Win0.5cM", "CommonTV 0.5 cM window", "#3b7ea1", ":", "s", 1.8),
    ]
    for key, lbl, col, ls, mk, lw in series_b:
        y = [float(m2[("0.10", n, key)]["auprc"]) for n in NOISES]
        ax.plot(x, y, label=lbl, color=col, linestyle=ls, marker=mk, linewidth=lw, markersize=5.5)
    ax.annotate(
        "1% err: 4.4× AllRare SNP\n(0.425 vs 0.097)",
        xy=(2.0, float(m2[("0.10", "err_1.0%", "CatReg_Hard2_nom")]["auprc"])),
        xytext=(0.75, 0.30),
        fontsize=7.8, color="#4a1486", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#faf6ff", edgecolor="#d4b9da", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#7b3294", lw=1.2),
    )
    ax.set_xticks(x)
    ax.set_xticklabels(NOISE_LABELS)
    ax.set_ylim(0, 0.67)
    ax.set_ylabel("Single-locus AUPRC (exact 1-of-11 + in-tract)")
    ax.set_title("B. Single-locus (< 1 cM) ranking precision (α = 10%)", fontweight="bold", loc="left")
    ax.grid(axis="y", alpha=0.25, linewidth=0.7)
    ax.legend(loc="upper center", ncol=2, frameon=True, facecolor="white", framealpha=0.95, edgecolor="#dddddd", fontsize=7.6)

    # --- Panel C: Module 2 foreign-tract burial recall at <= 5% locus FDR (alpha=25%) ---
    ax = axes[1, 0]
    bars_c = [
        ("AllRare_SNP_ora", "AllRare SNP (oracle ε)", "#008080"),
        ("AllRare_Win0.5cM", "AllRare 0.5 cM win", "#66c2a4"),
        ("CommonTV_Win0.5cM", "CommonTV 0.5 cM win", "#3b7ea1"),
        ("AtlasRare_nom", "AtlasRare clusters", "#d95f02"),
        ("CatReg_nom", "CatReg clusters", "#c0392b"),
    ]
    w = 0.155
    offs = np.linspace(-2 * w, 2 * w, len(bars_c))
    for off, (key, lbl, col) in zip(offs, bars_c):
        vals = [100.0 * float(m2d[("0.25", n, key)]["tract_fdr05"]) for n in NOISES]
        rects = ax.bar(x + off, vals, width=w * 0.92, label=lbl, color=col, edgecolor="white", linewidth=0.5)
        for r, v in zip(rects, vals):
            if v >= 5.0:
                ax.text(r.get_x() + r.get_width() / 2.0, v + 0.7, f"{v:.0f}", ha="center", va="bottom", fontsize=6.6, color="#222222")
    ax.text(
        3.02, 23.0,
        "AllRare SNP → 0.0%\nat ≥ 0.5% err\n(1-of-11 FDR ≤ 5%:\n≤ 2% all methods)",
        ha="center", va="bottom", fontsize=7.0, color="#333333",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8f8f8", edgecolor="#cccccc"),
    )
    ax.set_xticks(x)
    ax.set_xticklabels(NOISE_LABELS)
    ax.set_ylim(0, 44)
    ax.set_ylabel("Burials with ≥ 1 localized tract at ≤ 5% FDR (%)")
    ax.set_title("C. Single-locus (< 1 cM) foreign-tract detection (α = 25%)", fontweight="bold", loc="left")
    ax.grid(axis="y", alpha=0.25, linewidth=0.7)
    ax.legend(loc="upper center", ncol=3, frameon=True, facecolor="white", framealpha=0.95, edgecolor="#dddddd", fontsize=7.3)

    # --- Panel D: Module 3 real held-out fit_only cohorts (ROC AUC vs PC outliers + UDG audit) ---
    ax = axes[1, 1]
    meths_d = [
        ("CommonTV", "CommonTV"),
        ("AllRare_nom", "AllRare"),
        ("AtlasRare_nom", "AtlasRare"),
        ("CatReg_nom", "CatReg"),
        ("CatReg_Hard2_nom", "CatReg\nHard≥2"),
    ]
    xd = np.arange(len(meths_d))
    wd = 0.24
    auc_carp = [float(m3o[("carpathian_migration", k)]["auc_vs_pc"]) for k, _ in meths_d]
    auc_vik = [float(m3o[("viking_nw", k)]["auc_vs_pc"]) for k, _ in meths_d]
    auc_rom = [float(m3o[("roman_med", k)]["auc_vs_pc"]) for k, _ in meths_d]

    b1 = ax.bar(xd - wd, auc_carp, width=wd * 0.92, label="Carpathian Avar (n=343, 127 PC out.)", color="#1b365d")
    b2 = ax.bar(xd, auc_rom, width=wd * 0.92, label="Roman/Med (n=61, 21 PC out.)", color="#3b7ea1")
    b3 = ax.bar(xd + wd, auc_vik, width=wd * 0.92, label="Viking/NW Eur (n=205, 19 PC out.)", color="#d95f02")
    for bars in (b1, b2, b3):
        for r in bars:
            v = r.get_height()
            ax.text(r.get_x() + r.get_width() / 2.0, v + 0.014, f"{v:.2f}", ha="center", va="bottom", fontsize=6.7)
    ax.axhline(0.5, color="#666666", linestyle=":", linewidth=1.0)
    udg_all_m = 100.0 * float(m3u[("central_east_eur", "all", "udg_minus", "AllRare_nom")]["flagged_rate"])
    udg_all_t = 100.0 * float(m3u[("central_east_eur", "all", "udg_treated", "AllRare_nom")]["flagged_rate"])
    udg_h2_m = 100.0 * float(m3u[("central_east_eur", "all", "udg_minus", "CatReg_Hard2_nom")]["flagged_rate"])
    udg_h2_t = 100.0 * float(m3u[("central_east_eur", "all", "udg_treated", "CatReg_Hard2_nom")]["flagged_rate"])
    ax.text(
        0.02, 0.97,
        f"Central/East Eur UDG audit (n=129 vs 113):\n"
        f"AllRare: {udg_all_m:.1f}% minus vs {udg_all_t:.1f}% treated\n"
        f"Hard≥2: {udg_h2_m:.1f}% minus vs {udg_h2_t:.1f}% treated",
        transform=ax.transAxes, ha="left", va="top", fontsize=7.2, color="#222222",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8f8f8", edgecolor="#cccccc"),
    )
    ax.set_xticks(xd)
    ax.set_xticklabels([lbl for _, lbl in meths_d])
    ax.set_ylim(0.25, 1.24)
    ax.set_ylabel("ROC AUC vs independent PC1–PC10 outliers")
    ax.set_title("D. Real held-out burials (n = 609) & empirical UDG audit", fontweight="bold", loc="left")
    ax.grid(axis="y", alpha=0.25, linewidth=0.7)
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.95, edgecolor="#dddddd", fontsize=7.3)

    fig.suptitle(
        "Study 85: Multi-Marker Rare Haplotypes vs. Single SNPs for Blind Single-Burial (n = 1) Outlier Attribution",
        fontsize=12.5, fontweight="bold", y=0.985,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    FIG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG, dpi=220)
    print(f"Saved {FIG} ({FIG.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
