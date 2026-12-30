#!/usr/bin/env python3
"""Generate publication-quality 4-panel summary figure for Study 86."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures" / "mini_y_benchmark.png"

NOISES = ["clean", "err_0.5%", "err_1.0%", "batch_0.5%"]
NOISE_LABELS = ["Clean", "0.5% err", "1.0% err", "0.5% batch"]
RINGS = ["near_0.05-0.5cM", "mid_0.5-1.5cM", "far_1.5-4.0cM", "diff_chrom_null"]
RING_LABELS = ["0.05–0.5 cM\n(near)", "0.5–1.5 cM\n(mid)", "1.5–4.0 cM\n(far)", "Diff-chr\n(null)"]


def read_tsv(name: str) -> list[dict[str, str]]:
    with (OUT / f"{name}.tsv").open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    t1m = {(r["noise"], r["method"]): r for r in read_tsv("track1_mendelian")}
    t1p = {(r["noise"], r["method"]): r for r in read_tsv("track1_parent_of_origin")}
    t1o = {(r["noise"], r["method"]): r for r in read_tsv("track1_outmarriage_sorting")}
    t2f = {(r["noise"], r["method"], r["ring"]): r for r in read_tsv("track2_flanking_ibs")}
    t2c = {(r["noise"], r["method"]): r for r in read_tsv("track2_admixed_quadrant")}

    plt.rcParams.update({
        "font.size": 9.3,
        "axes.titlesize": 10.3,
        "axes.labelsize": 9.3,
        "xtick.labelsize": 8.4,
        "ytick.labelsize": 8.4,
        "legend.fontsize": 7.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.4, 9.4), dpi=220)

    # --- Panel A: Track 1A Mendelian T1/T0 signal-to-noise across noise ladder ---
    ax = axes[0, 0]
    x = np.arange(len(NOISES))
    series_a = [
        ("MiniY_All", "Mini-Y All (969)", "#7b3294", "-", "o", 2.3),
        ("MiniY_Tier1", "Mini-Y Tier-1 m≥3 (274)", "#c0392b", "-", "s", 2.1),
        ("RegRareSNP_Matched", "Regional rare SNP matched (969)", "#008080", "-", "^", 2.1),
        ("RegRareSNP_All", "Regional rare SNP all (22.6k)", "#3b7ea1", "--", "v", 1.7),
        ("MatchedRareSNP", "Unfiltered rare SNP (969)", "#777777", ":", "D", 1.5),
    ]
    for key, lbl, col, ls, mk, lw in series_a:
        y = [float(t1m[(n, key)]["t1_over_t0"]) for n in NOISES]
        ax.plot(x, y, label=lbl, color=col, linestyle=ls, marker=mk, linewidth=lw, markersize=5.8)

    ax.annotate(
        "1.0% err: 17.4× higher\n(133.7 vs 7.7)",
        xy=(2.0, float(t1m[("err_1.0%", "MiniY_All")]["t1_over_t0"])),
        xytext=(1.22, 46.0),
        fontsize=7.6, color="#4a1486", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#faf6ff", edgecolor="#d4b9da", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#7b3294", lw=1.2),
    )
    ax.text(
        0.02, 0.97,
        "Carrier-parent dropout (1-SNP floor ≈ 50%):\n"
        f"Clean: Tier-1 {100*float(t1m[('clean','MiniY_Tier1')]['parent_dropout']):.1f}% vs RegSNP {100*float(t1m[('clean','RegRareSNP_Matched')]['parent_dropout']):.1f}%\n"
        f"1% err: Tier-1 {100*float(t1m[('err_1.0%','MiniY_Tier1')]['parent_dropout']):.1f}% vs RegSNP {100*float(t1m[('err_1.0%','RegRareSNP_Matched')]['parent_dropout']):.1f}%",
        transform=ax.transAxes, ha="left", va="top", fontsize=7.1, color="#222222",
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#f8f8f8", edgecolor="#cccccc"),
    )
    ax.set_xticks(x)
    ax.set_xticklabels(NOISE_LABELS)
    ax.set_ylim(0, 248)
    ax.set_ylabel("Mendelian signal-to-noise (T₁ / T₀)")
    ax.set_title("A. Track 1A: Pedigree Mendelian fidelity (146 real trios, 0 catalog)", fontweight="bold", loc="left")
    ax.grid(axis="y", alpha=0.25, linewidth=0.7)
    ax.legend(loc="upper right", ncol=1, frameon=True, facecolor="white", framealpha=0.95, edgecolor="#dddddd", fontsize=7.0)

    # --- Panel B: Track 1A/1B Pedigree Continuity & Discordant-Trio Parent-of-Origin ---
    ax = axes[0, 1]
    groups_b = [
        "3-gen continuity\nG₁|G₀&G₂ (clean)",
        "3-gen continuity\nG₁|G₀&G₂ (1% err)",
        "Discordant PoO\nrecall (n=41)",
        "Discordant PoO\ncall prec (clean)",
    ]
    xb = np.arange(len(groups_b))
    meths_b = [
        ("MiniY_Tier1", "Mini-Y Tier-1 (m≥3)", "#c0392b"),
        ("MiniY_All", "Mini-Y All (969)", "#7b3294"),
        ("RegRareSNP_Matched", "RegRareSNP Matched", "#008080"),
        ("RegRareSNP_All", "RegRareSNP All (22.6k)", "#3b7ea1"),
    ]
    w = 0.185
    offs = np.linspace(-1.5 * w, 1.5 * w, len(meths_b))
    for off, (mkey, lbl, col) in zip(offs, meths_b):
        vals = [
            100.0 * float(t1m[("clean", mkey)]["c3_mid_rate"]),
            100.0 * float(t1m[("err_1.0%", mkey)]["c3_mid_rate"]),
            100.0 * float(t1p[("clean", mkey)]["disc_child_recall"]),
            100.0 * float(t1p[("clean", mkey)]["disc_call_prec"]),
        ]
        rects = ax.bar(xb + off, vals, width=w * 0.90, label=lbl, color=col, edgecolor="white", linewidth=0.5)
        for r, v in zip(rects, vals):
            ax.text(r.get_x() + r.get_width() / 2.0, v + 1.2, f"{v:.0f}", ha="center", va="bottom", fontsize=6.8, color="#222222")

    ax.text(
        0.02, 0.97,
        "Standard baselines (Track 1B & 1C):\n"
        "• External IBD ≥ 12 cM PoO: 0 / 41 (0%)\n"
        f"• Leobersdorf vs Mödling AUC:\n"
        f"  PCA {float(t1o[('clean','PCA_PC1_10')]['auc_leobersdorf_vs_modling']):.3f} > "
        f"RegSNP-All {float(t1o[('clean','RegRareSNP_All')]['auc_leobersdorf_vs_modling']):.3f} > "
        f"Mini-Y {float(t1o[('clean','MiniY_All')]['auc_leobersdorf_vs_modling']):.3f}",
        transform=ax.transAxes, ha="left", va="top", fontsize=7.0, color="#222222",
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#f8f8f8", edgecolor="#cccccc"),
    )
    ax.set_xticks(xb)
    ax.set_xticklabels(groups_b)
    ax.set_ylim(0, 128)
    ax.set_ylabel("Rate (%)")
    ax.set_title("B. Track 1B/1C: 3-gen tracing, parent-of-origin & baselines", fontweight="bold", loc="left")
    ax.grid(axis="y", alpha=0.25, linewidth=0.7)
    ax.legend(loc="upper right", ncol=1, frameon=True, facecolor="white", framealpha=0.95, edgecolor="#dddddd", fontsize=7.1)

    # --- Panel C: Track 2B Physical local flanking IBS excess decay across cM rings ---
    ax = axes[1, 0]
    xr = np.arange(len(RINGS))
    curves_c = [
        ("clean", "MiniY_All", "Mini-Y All (clean)", "#7b3294", "-", "o", -0.09, 2.2),
        ("err_1.0%", "MiniY_All", "Mini-Y All (1.0% err)", "#7b3294", "--", "o", -0.03, 1.8),
        ("clean", "MiniY_Tier1", "Mini-Y Tier-1 (clean)", "#c0392b", "-", "s", 0.03, 2.0),
        ("clean", "RegRareSNP_Matched", "RegRareSNP Matched (clean)", "#008080", "-", "^", 0.09, 2.1),
        ("err_1.0%", "RegRareSNP_Matched", "RegRareSNP Matched (1.0% err)", "#008080", "--", "^", 0.14, 1.9),
    ]
    ax.axhline(0.0, color="#444444", linestyle=":", linewidth=1.0, zorder=0)
    for nz, mkey, lbl, col, ls, mk, dx, lw in curves_c:
        ys = [float(t2f[(nz, mkey, r)]["com_ibs_excess"]) for r in RINGS]
        es = [1.96 * float(t2f[(nz, mkey, r)]["com_se"]) for r in RINGS]
        ax.errorbar(
            xr + dx, ys, yerr=es, label=lbl, color=col, linestyle=ls, marker=mk,
            linewidth=lw, markersize=5.2, capsize=2.8, elinewidth=1.0,
        )
    ax.annotate(
        "RegRareSNP @ 1% err\ncollapses to −0.0008",
        xy=(0.14, float(t2f[("err_1.0%", "RegRareSNP_Matched", "near_0.05-0.5cM")]["com_ibs_excess"])),
        xytext=(1.15, -0.0074),
        fontsize=7.5, color="#005a5a", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.23", facecolor="#f0fafa", edgecolor="#99d8d8", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#008080", lw=1.2),
    )
    ax.text(
        0.98, 0.97,
        "IBD ≥ 12 cM horizon (fit_only):\n"
        "• Δt ≥ 500 yr: only 3 pairs (0 ≥ 2,000 yr)\n"
        "• Mini-Y All: 24,537 unique pairs (0 IBD)",
        transform=ax.transAxes, ha="right", va="top", fontsize=7.2, color="#222222",
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#f8f8f8", edgecolor="#cccccc"),
    )
    ax.set_xticks(xr)
    ax.set_xticklabels(RING_LABELS)
    ax.set_ylim(-0.0095, 0.0255)
    ax.set_ylabel("Common-TV flanking IBS excess over PC-matched peers")
    ax.set_title("C. Track 2B: Physical flanking haplotype sharing (Δt ≥ 500 yr, 0 IBD)", fontweight="bold", loc="left")
    ax.grid(axis="y", alpha=0.25, linewidth=0.7)
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.56), frameon=True, facecolor="white", framealpha=0.95, edgecolor="#dddddd", fontsize=7.1)

    # --- Panel D: Track 2B/2C Near-Flanking IBS across Noise + Cross-Continental Admixed Quadrant ---
    ax = axes[1, 1]
    conds_d = [
        ("All ≥500 yr\nClean", "all", "clean"),
        ("All ≥500 yr\n0.5% err", "all", "err_0.5%"),
        ("All ≥500 yr\n1.0% err", "all", "err_1.0%"),
        ("All ≥500 yr\n0.5% batch", "all", "batch_0.5%"),
        ("EUR↔non-EUR\nClean", "admix", "clean"),
        ("EUR↔non-EUR\n1.0% err", "admix", "err_1.0%"),
    ]
    xd = np.arange(len(conds_d))
    meths_d = [
        ("MiniY_Tier1", "Mini-Y Tier-1 (m≥3)", "#c0392b"),
        ("MiniY_All", "Mini-Y All (969)", "#7b3294"),
        ("RegRareSNP_Matched", "RegRareSNP Matched", "#008080"),
    ]
    wd = 0.25
    offs_d = [-wd, 0.0, wd]
    ax.axhline(0.0, color="#444444", linestyle=":", linewidth=1.0, zorder=0)
    ax.axvline(3.5, color="#888888", linestyle="--", linewidth=1.0, zorder=0)
    ax.axvspan(3.5, 5.6, color="#f7f2fb", alpha=0.55, zorder=0)

    for off, (mkey, lbl, col) in zip(offs_d, meths_d):
        vals = []
        zs = []
        for _, kind, nz in conds_d:
            if kind == "all":
                vals.append(float(t2f[(nz, mkey, "near_0.05-0.5cM")]["com_ibs_excess"]))
                zs.append(float(t2f[(nz, mkey, "near_0.05-0.5cM")]["com_z"]))
            else:
                vals.append(float(t2c[(nz, mkey)]["near_ibs_excess"]))
                zs.append(float(t2c[(nz, mkey)]["near_z"]))
        rects = ax.bar(xd + off, vals, width=wd * 0.90, label=lbl, color=col, edgecolor="white", linewidth=0.5, zorder=2)
        for r, v, z in zip(rects, vals, zs):
            y_txt = v + 0.0006 if v >= 0 else v - 0.0006
            va = "bottom" if v >= 0 else "top"
            ax.text(r.get_x() + r.get_width() / 2.0, y_txt, f"{z:.1f}", ha="center", va=va, fontsize=6.6, color="#222222", rotation=0)

    ax.text(
        4.52, 0.0294,
        "Beyond IBD & PCA\n(median PC dist ≈ 40)\n(bar labels = bootstrap z)",
        ha="center", va="top", fontsize=7.2, color="#4a1486", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#d4b9da", lw=0.8),
    )
    ax.set_xticks(xd)
    ax.set_xticklabels([c[0] for c in conds_d], fontsize=7.9)
    ax.set_xlim(-0.5, 5.55)
    ax.set_ylim(-0.0038, 0.0308)
    ax.set_ylabel("Near (0.05–0.5 cM) common-TV IBS excess")
    ax.set_title("D. Track 2B/2C: Noise resilience & cross-continental admixed quadrant", fontweight="bold", loc="left")
    ax.grid(axis="y", alpha=0.25, linewidth=0.7)
    ax.legend(loc="upper left", ncol=1, frameon=True, facecolor="white", framealpha=0.95, edgecolor="#dddddd", fontsize=7.4)

    fig.suptitle(
        "Study 86: Autosomal \"Mini-Y\" Rare Haplotypes vs. Regional Single Rare SNPs, Standard IBD (≥ 12 cM), and PCA",
        fontsize=12.4, fontweight="bold", y=0.985,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.962))
    FIG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG, dpi=220)
    print(f"Saved {FIG} ({FIG.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
