#!/usr/bin/env python3
"""Build summary figure for Study 75 from tracked outputs/*.tsv."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIGS = HERE / "figures"


def _read_tsv(name: str) -> list[dict[str, str]]:
    with (OUT / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _f(v: str) -> float:
    return float(v) if v not in ("", ".") else float("nan")


def main() -> None:
    meta = {(r["group"], r["metric"]): r for r in _read_tsv("group_meta_summary.tsv")}
    corrs = {(r["scope"], r["external_benchmark"], r["autosomal_metric"]): r for r in _read_tsv("benchmark_correlations.tsv")}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.9), dpi=200)
    plt.rcParams.update({"font.size": 9.3})

    # Panel A: Pooled IVW F-M beta across site groups from all -> lfokin -> onecomp vs OOA negative control
    grps = [
        ("Patrilocal_10_controls", "Patrilocal\nControls (10)"),
        ("HeldOut_Patrilocal_controls", "Held-Out\nPatrilocal (9)"),
        ("Uniparental_patrilocal_topQ", "Top Unip.\nPatrilocal (21)"),
        ("Bilateral_Urban_5_controls", "Bilateral/\nUrban (5)"),
        ("Uniparental_nonpat_bottom", "Non-Pat.\nUnip. (44)"),
        ("Matrilocal_2_controls", "Winterbourne\nKingston (1)"),
    ]
    gx = np.arange(len(grps))
    w = 0.20
    series = [
        ("lc_all_post", "#08519c", "site-rare LC (all burials)"),
        ("lc_lfokin_post", "#3182bd", "site-rare LC (leave-kin-out)"),
        ("lc_onecomp_post", "#9ecae1", "site-rare LC (1 rep/component)"),
        ("neg_ooa_post", "#969696", "Neg. control (deep OOA)"),
    ]
    for offset, (mkey, col, lab) in zip((-1.5 * w, -0.5 * w, 0.5 * w, 1.5 * w), series):
        vals = [_f(meta[(g, mkey)]["ivw_beta"]) for g, _ in grps]
        ses = [1.96 * _f(meta[(g, mkey)]["ivw_se"]) for g, _ in grps]
        ax1.bar(gx + offset, vals, width=w, yerr=ses, capsize=2.2, color=col, label=lab, edgecolor="none")
    ax1.axhline(0.0, color="#222222", lw=0.9)
    ax1.set_xticks(gx)
    ax1.set_xticklabels([lab for _, lab in grps], fontsize=8.2)
    ax1.set_ylabel("IVW Female − Male posterior rate (per 100 loci, 95% CI)")
    ax1.set_title("A. Patrilocal Signal Attenuates Under Component Deduplication")
    ax1.grid(axis="y", alpha=0.25)
    ax1.legend(loc="lower left", fontsize=7.6, frameon=True, framealpha=0.94)

    # Panel B: Cross-site Spearman rho vs external benchmarks (HighPower >=8M, >=8F)
    rows_b = [
        ("Unip. vs IBD\n(benchmark check)", "unip_pat_full", "CHECK_ibd_pat_asym", "#1b7837"),
        ("LC all\nvs H_mt − H_Y", "unip_pat_full", "site_rare_lc_all_post", "#2171b5"),
        ("LC leave-kin-out\nvs H_mt − H_Y", "unip_pat_full", "site_rare_lc_lfokin_post", "#4292c6"),
        ("LC 1 rep/comp\nvs H_mt − H_Y", "unip_pat_full", "site_rare_lc_onecomp_post", "#9ecae1"),
        ("LC all\nvs IBD M−F", "ibd_pat_asym", "site_rare_lc_all_post", "#2171b5"),
        ("LC leave-kin-out\nvs IBD M−F", "ibd_pat_asym", "site_rare_lc_lfokin_post", "#4292c6"),
        ("S73 outside-reg\nvs H_mt − H_Y", "unip_pat_full", "outside_region_s73_post", "#d95f02"),
        ("Neg. ctrl OOA\nvs H_mt − H_Y", "unip_pat_full", "neg_ctrl_deep_ooa_post", "#969696"),
    ]
    by = np.arange(len(rows_b))[::-1]
    rhos = [_f(corrs[("HighPower_8M8F_sites", eb, am)]["spearman_rho"]) for _, eb, am, _ in rows_b]
    pvals = [_f(corrs[("HighPower_8M8F_sites", eb, am)]["perm_p_two_sided"]) for _, eb, am, _ in rows_b]
    cols = [c for _, _, _, c in rows_b]
    ax2.barh(by, rhos, height=0.62, color=cols)
    ax2.axvline(0.0, color="#222222", lw=0.9)
    for yi, rv, pv in zip(by, rhos, pvals):
        ha = "left" if rv >= 0 else "right"
        dx = 0.015 if rv >= 0 else -0.015
        ax2.text(rv + dx, yi, f"ρ={rv:+.2f} (p={pv:.3f})", va="center", ha=ha, fontsize=7.8)
    ax2.set_yticks(by)
    ax2.set_yticklabels([lab for lab, _, _, _ in rows_b], fontsize=8.1)
    ax2.set_xlim(-0.54, 0.78)
    ax2.set_xlabel("Cross-site Spearman ρ (high-power sites ≥8 M, ≥8 F)")
    ax2.set_title("B. External Patrilocality Benchmarks vs. Autosomal Pattern Metrics")
    ax2.grid(axis="x", alpha=0.25)

    fig.tight_layout()
    FIGS.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGS / "fig1_sex_biased_mobility_benchmark.png", dpi=200)
    fig.savefig(FIGS / "fig1_sex_biased_mobility_benchmark.pdf")
    plt.close(fig)
    print("Wrote figures to", FIGS)


if __name__ == "__main__":
    main()
