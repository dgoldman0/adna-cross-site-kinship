#!/usr/bin/env python3
"""Generate Study 72 Stage 1 publication figure (bottleneck funnel, recovery, control FPR)."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def build_figure(outputs_dir: Path, figures_dir: Path) -> None:
    funnel = _read_tsv(outputs_dir / "post_collapse_opportunities.tsv")
    cal = _read_tsv(outputs_dir / "calibration_summary.tsv")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 200,
    })

    fig, axes = plt.subplots(1, 3, figsize=(17.2, 5.4), gridspec_kw={"width_ratios": [1.05, 1.25, 1.15]})
    fig.subplots_adjust(left=0.10, right=0.985, top=0.84, bottom=0.16, wspace=0.34)

    # ------------------------------------------------------------------
    # Panel A: Opportunity Collapse Funnel (1,400 -> 317 -> 0 in >=10 band)
    # ------------------------------------------------------------------
    ax = axes[0]
    prim = [r for r in funnel if r["collapse_mode"] == "links_and_accepted_rels"]
    arms = [r for r in funnel if r["collapse_mode"] == "plus_pedigree_arms"]

    pre_total = sum(int(r["pre_collapse_both_baselines"]) for r in prim)
    prim_surv = sum(int(r["post_spanning_comp_excl"]) for r in prim)
    prim_ok = sum(int(r["fully_assessable_and_calibrated"]) for r in prim)
    arms_ok = sum(int(r["fully_assessable_and_calibrated"]) for r in arms)
    prim_10plus = sum(int(r["band_10_19"]) + int(r["band_20_plus"]) for r in prim)

    stages = [
        "Pre-collapse\n(opportunities.tsv)",
        "Primary collapse\n(links + rels)",
        "Assessable &\ncalibrated (5-9)",
        "With pedigree\narms (Lag 1)",
        "Validation band\n10-19 or 20+",
    ]
    counts = [pre_total, prim_surv, prim_ok, arms_ok, prim_10plus]
    colors_a = ["#94a3b8", "#64748b", "#2563eb", "#0ea5e9", "#dc2626"]
    y_pos = np.arange(len(stages))[::-1]
    bars = ax.barh(y_pos, counts, height=0.58, color=colors_a, edgecolor="#1e293b", linewidth=0.6)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(stages, fontsize=8.3)
    ax.set_xlim(0, 1950)
    ax.set_xlabel("Directed (A, B, lag) comparisons")
    ax.set_title("A. Post-Collapse Coverage Bottleneck")
    ax.grid(axis="x", linestyle=":", alpha=0.5)

    notes_a = [
        f"{pre_total:,}\n(1,181 / 195 / 24)",
        f"{prim_surv:,} (max min-cell = 8)",
        f"{prim_ok:,} (155 unique 4-cells)",
        f"{arms_ok:,} (0 Lag-2/3)",
        "0 / 317 (0%)",
    ]
    for bar, note in zip(bars, notes_a):
        w = bar.get_width()
        ax.text(w + 28, bar.get_y() + bar.get_height() / 2, note, va="center", ha="left", fontsize=7.8, color="#0f172a")

    ax.text(
        0.97, 0.05,
        "90.2% (286/317) are\nCentral Europe 0-999 CE\n(max min-cell = 8 comps)",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8fafc", edgecolor="#cbd5e1", linewidth=0.8),
    )

    # ------------------------------------------------------------------
    # Panel B: 25% Migration Even-Direction Recovery Across Methods & Regimes
    # ------------------------------------------------------------------
    ax = axes[1]
    lookup = {(r["regime"], r["size_band"], r["condition"], r["method"]): r for r in cal}
    methods_plot = [
        ("patterns", "Local patterns", "#2563eb"),
        ("patterns_no_ooa_struct", "Patterns (S73 clean)", "#60a5fa"),
        ("same_markers", "Same-marker SNPs", "#f59e0b"),
        ("rare_tvs", "<3% ref TVs", "#10b981"),
        ("pca10", "10-PC ancestry", "#7c3aed"),
        ("patterns_pc10_adj", "Patterns (10-PC adj)", "#94a3b8"),
    ]
    groups = [
        ("WithinEurope", "5-9", "Within-Europe\n(5-9, actual)"),
        ("InterRegional", "5-9", "Caucasus-Carp.\n(5-9, actual)"),
        ("InterRegional", "20+", "Caucasus-Carp.\n(20+, ideal)"),
        ("CrossContinental", "20+", "EastAsia-Carp.\n(20+, stress)"),
    ]
    x = np.arange(len(groups)) * 1.15
    n_m = len(methods_plot)
    bw = 0.14
    for mi, (mkey, mlabel, mcol) in enumerate(methods_plot):
        vals = [100.0 * float(lookup[(reg, band, "forward_25pct", mkey)]["even_fwd_rate"]) for reg, band, _ in groups]
        offs = (mi - (n_m - 1) / 2.0) * bw
        ax.bar(x + offs, vals, width=bw * 0.90, label=mlabel, color=mcol, edgecolor="#1e293b", linewidth=0.4)
        for xi, v in zip(x + offs, vals):
            if v >= 5.0:
                lbl = f"{v:.1f}%" if abs(v - round(v)) > 0.15 else f"{v:.0f}%"
                y_bump = 3.2 if (mkey == "patterns_no_ooa_struct" and v >= 5.0) else 1.3
                ax.text(xi, v + y_bump, lbl, ha="center", va="bottom", fontsize=6.5, color="#0f172a")

    ax.axhline(80.0, color="#dc2626", linestyle="--", linewidth=1.2, label="Pre-reg. 80% gate")
    ax.set_xticks(x)
    ax.set_xticklabels([g[2] for g in groups], fontsize=8.2)
    ax.set_ylim(0, 108)
    ax.set_ylabel("Even-chrom directional recovery (%)")
    ax.set_title("B. 25% Introduction Recovery (200 draws)")
    ax.grid(axis="y", linestyle=":", alpha=0.5)
    ax.legend(loc="upper left", fontsize=7.3, ncol=2, frameon=True, facecolor="white", framealpha=0.95)

    # ------------------------------------------------------------------
    # Panel C: Negative & Ambiguous Control False-Direction Rates (20+ CrossContinental)
    # ------------------------------------------------------------------
    ax = axes[2]
    ctrl_specs = [
        ("null_0pct", "0% Null"),
        ("lab_coverage_shift", "50% Cov. shift"),
        ("kin_cluster", "1-site kin cluster"),
        ("stationary_shared_25pct", "Stationary 25%"),
        ("founder_drift", "3-founder drift"),
        ("symmetric_exchange_25pct", "Symm. exchange"),
        ("common_third_source_25pct", "Common 3rd src"),
    ]
    y_c = np.arange(len(ctrl_specs))[::-1]
    ctrl_methods = [
        ("patterns", "Local patterns", "#2563eb", "o"),
        ("same_markers", "Same-marker SNPs", "#f59e0b", "s"),
        ("pca10", "10-PC ancestry", "#7c3aed", "^"),
        ("patterns_pc10_adj", "Patterns (10-PC adj)", "#64748b", "D"),
    ]
    offsets_c = [0.21, 0.07, -0.07, -0.21]
    for (mkey, mlabel, mcol, mk), dy in zip(ctrl_methods, offsets_c):
        vals = [100.0 * float(lookup[("CrossContinental", "20+", ckey, mkey)]["even_any_dir_rate"]) for ckey, _ in ctrl_specs]
        ax.scatter(vals, y_c + dy, s=34, color=mcol, marker=mk, label=mlabel, zorder=3, edgecolors="#0f172a", linewidths=0.4)
        for v, yi in zip(vals, y_c + dy):
            ax.plot([0, v], [yi, yi], color=mcol, alpha=0.35, linewidth=1.2, zorder=2)

    ax.axvline(5.0, color="#dc2626", linestyle="--", linewidth=1.2, label="Pre-reg. 5% FPR gate")
    ax.set_yticks(y_c)
    ax.set_yticklabels([c[1] for c in ctrl_specs], fontsize=8.3)
    ax.set_xlim(-1.5, 62)
    ax.set_xlabel("False directional call rate (%)")
    ax.set_title("C. Control FPR (EastAsia-Carp., 20+ band)")
    ax.grid(axis="x", linestyle=":", alpha=0.5)
    ax.legend(loc="upper right", fontsize=7.4, frameon=True, facecolor="white", framealpha=0.92)

    fig.suptitle(
        "Study 72 Stage 1 (Pre-Unblinding): Post-Collapse Coverage Bottleneck and Artificial-History Calibration",
        fontsize=12, fontweight="bold", y=0.96,
    )

    figures_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        out_path = figures_dir / f"fig1_study72_calibration_and_bottleneck.{ext}"
        fig.savefig(out_path, dpi=220 if ext == "png" else None)
    plt.close(fig)
    print(f"Wrote {figures_dir / 'fig1_study72_calibration_and_bottleneck.png'} and .pdf")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs", type=Path, default=Path(__file__).resolve().parent / "outputs")
    parser.add_argument("--figures", type=Path, default=Path(__file__).resolve().parent / "figures")
    args = parser.parse_args()
    build_figure(args.outputs, args.figures)


if __name__ == "__main__":
    main()
