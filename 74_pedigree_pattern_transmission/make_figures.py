#!/usr/bin/env python3
"""Build compact publication figures for Study 74 from tracked outputs/*.tsv."""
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


def make_fig1() -> None:
    m1b = _read_tsv("module1b_pseudohaploid_curve.tsv")
    m1 = _read_tsv("module1_mendelian_transmission.tsv")
    m1_map = {(r["pattern_group"], r["call_rule"], r["udg_stratum"]): r for r in m1}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8), dpi=200)
    plt.rcParams.update({"font.size": 9.5})

    # Panel A: Pseudohaploid curve vs analytical prediction
    x = np.arange(len(m1b))
    labels = [r["m_obs_bin"].replace("m_obs=", "m=").replace("m_obs>=", "m≥") for r in m1b]
    obs_t1 = [_f(r["t1_minor2_rate"]) for r in m1b]
    pred_t1 = [_f(r["t1_pseudo_exact_pred"]) for r in m1b]
    obs_drop = [_f(r["both_parents_nc_given_ch_rate"]) for r in m1b]
    pred_drop = [_f(r["parent_zero_dropout_pred"]) for r in m1b]
    ns = [int(r["t1_minor2_n"]) for r in m1b]

    ax1.plot(x, pred_t1, "--", color="#1f5a8a", lw=2.0, label=r"Analytical $T_1 = 0.5[1-(1+m)2^{-m}]$")
    ax1.plot(x, obs_t1, "o-", color="#0b3c5d", lw=2.2, ms=6.5, label="Observed $T_1$ (≥2 minor calls)")
    ax1.plot(x, pred_drop, ":", color="#b85d19", lw=1.8, label=r"Analytical parent dropout $2^{-m}$")
    ax1.plot(x, obs_drop, "s-", color="#d95f02", lw=1.8, ms=5.5, label="Observed both parents NC | child carrier")
    ax1.axhline(0.50, color="#666666", lw=1.0, ls="-.", alpha=0.6, label="Diploid Mendelian expectation (0.50)")
    for xi, yi, ni in zip(x, obs_t1, ns):
        if np.isfinite(yi):
            ax1.annotate(f"n={ni}", (xi, yi), textcoords="offset points", xytext=(0, 8),
                         ha="center", fontsize=7.8, color="#0b3c5d")
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels)
    ax1.set_ylim(-0.02, 0.72)
    ax1.set_ylabel("Probability")
    ax1.set_xlabel("Observed markers in child / parents ($m_{obs}$)")
    ax1.set_title("A. Pseudohaploid Mendelian Transmission & Dropout Curve")
    ax1.grid(axis="y", alpha=0.25)
    ax1.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.94)

    # Panel B: Trio Mendelian ladder across pattern tiers
    tiers = [
        ("rare_m2", "Rare\n(m=2)"),
        ("rare_m3plus", "Rare\n(m≥3)"),
        ("study73_regional", "Study 73\nRegional"),
        ("study73_regional_tier1", "Study 73\nTier-1"),
        ("local_combination", "Local\nComb."),
        ("biography_short_ld", "Bio.\nshort_ld"),
    ]
    tx = np.arange(len(tiers))
    w = 0.19
    t0s = [_f(m1_map[(k, "flag_default", "all")]["t0_rate"]) for k, _ in tiers]
    us = [_f(m1_map[(k, "flag_default", "all")]["unrel_site_marg_rate"]) for k, _ in tiers]
    t1s = [_f(m1_map[(k, "flag_default", "all")]["t1_rate"]) for k, _ in tiers]
    t1_lo = [_f(m1_map[(k, "flag_default", "all")]["t1_ci_lo"]) for k, _ in tiers]
    t1_hi = [_f(m1_map[(k, "flag_default", "all")]["t1_ci_hi"]) for k, _ in tiers]
    t2s = [_f(m1_map[(k, "flag_default", "all")]["t2_rate"]) for k, _ in tiers]

    ax2.bar(tx - 1.5 * w, t0s, width=w, color="#9e9e9e", label="$T_0$ (0 carrier parents)")
    ax2.bar(tx - 0.5 * w, us, width=w, color="#6baed6", label="$U_{site}$ (site unrelated)")
    t1_err = np.vstack([
        [max(0.0, v - lo) if np.isfinite(lo) else 0.0 for v, lo in zip(t1s, t1_lo)],
        [max(0.0, hi - v) if np.isfinite(hi) else 0.0 for v, hi in zip(t1s, t1_hi)],
    ])
    ax2.bar(tx + 0.5 * w, t1s, width=w, yerr=t1_err, capsize=2.5, color="#2171b5", label="$T_1$ (1 carrier parent, 95% CI)")
    ax2.bar(tx + 1.5 * w, t2s, width=w, color="#08306b", label="$T_2$ (2 carrier parents)")
    ax2.set_xticks(tx)
    ax2.set_xticklabels([lab for _, lab in tiers], fontsize=8.5)
    ax2.set_ylim(0, 1.08)
    ax2.set_ylabel("Child carrier rate (cf ≥ 0.50)")
    ax2.set_title("B. Trio Mendelian Ladder Across Catalog Tiers (n = 146 Trios)")
    ax2.grid(axis="y", alpha=0.25)
    ax2.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.92)

    fig.tight_layout()
    FIGS.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGS / "fig1_mendelian_and_pseudohaploid.png", dpi=200)
    fig.savefig(FIGS / "fig1_mendelian_and_pseudohaploid.pdf")
    plt.close(fig)


def make_fig2() -> None:
    m2 = _read_tsv("module2_biography_dissolution.tsv")
    m2_map = {r["pattern_id"]: r for r in m2}
    m4 = _read_tsv("module4_cross_scale_integrity.tsv")
    m4_map = {(r["relation_type"], r["edge_class"], r["distance_bin"]): r for r in m4}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 4.9), dpi=200)

    # Panel A: Biography dissolution across assortative vs mixed trios, PC, and 3-gen/4-gen chains
    bios = [
        ("hpat_685c92bd9ef3", "Carpathian\n9ef3 (16)"),
        ("hpat_e7a7b55f1bc9", "Global\n1bc9 (16)"),
        ("hpat_3730864017d9", "Global\n17d9 (16)"),
        ("hpat_569d98e75378", "Global\n5378 (12)"),
        ("hpat_cf7b47cd6965", "Global\n6965 (16)"),
        ("Pooled_28", "Pooled\n28 Bios"),
    ]
    bx = np.arange(len(bios))
    w = 0.20
    pc_ret = [_f(m2_map[k]["pc_ret_rate_ge2"]) for k, _ in bios]
    mix_ret = [_f(m2_map[k]["trio_mix_ret_rate"]) for k, _ in bios]
    both_ret = [_f(m2_map[k]["trio_both_ret_rate"]) for k, _ in bios]
    sib_disc = [_f(m2_map[k]["sib_disc_ge2_rate"]) for k, _ in bios]

    ax1.bar(bx - 1.5 * w, both_ret, width=w, color="#1b7837", label="Trio assortative (both ≥2) ret.")
    ax1.bar(bx - 0.5 * w, pc_ret, width=w, color="#2171b5", label="All PC (parent ≥2) ret.")
    ax1.bar(bx + 0.5 * w, mix_ret, width=w, color="#f1a340", label="Trio mixed (1≥2, 1=0) ret.")
    ax1.bar(bx + 1.5 * w, sib_disc, width=w, color="#b2182b", alpha=0.82, label="Full-sib ≥2 discordance")
    ax1.set_xticks(bx)
    ax1.set_xticklabels([lab for _, lab in bios], fontsize=8.3)
    ax1.set_ylim(0, 0.85)
    ax1.set_ylabel("Chromosome retention / sibling discordance rate")
    ax1.set_title("A. Multi-Chromosome Biography Retention & Sibling Splintering")
    ax1.grid(axis="y", alpha=0.25)
    ax1.legend(loc="upper right", fontsize=7.5, frameon=True, framealpha=0.92)

    # Panel B: Cross-scale interior vs flank vs unshared across meiosis depth
    groups = [
        ("PC\n(1 meiosis)", "directed_pc_shared_core", "directed_pc_unshared_core"),
        ("Full Sibs\n(2 meioses)", "full_sib_shared_core", "full_sib_unshared_core"),
        ("Grandparent\n(2 meioses)", "grandparent_gc_shared_core", "grandparent_gc_unshared_core"),
        ("Distant Ped.\n(2+ degree)", "distant_ped_shared_core", None),
    ]
    gx = np.arange(len(groups) + 1)
    int_v, flk_v, uns_v = [], [], []
    for _, sh, un in groups:
        int_v.append(_f(m4_map.get((sh, "interior_contains_scale", "interior"), {"cond_concordance": "."})["cond_concordance"]))
        flk_v.append(_f(m4_map.get((sh, "flank_short_ld", "flank_all"), {"cond_concordance": "."})["cond_concordance"]))
        uns_v.append(_f(m4_map.get((un, "interior_unshared_control", "unshared"), {"cond_concordance": "."})["cond_concordance"]) if un else float("nan"))
    # Add trio parent-exclusive copy separation as final group
    int_v.append(_f(m4_map[("trio_parent_excl_core", "interior_vs_transmitting_parent", "interior")]["cond_concordance"]))
    flk_v.append(_f(m4_map[("trio_parent_excl_core", "flank_vs_transmitting_parent", "flank_all")]["cond_concordance"]))
    uns_v.append(_f(m4_map[("trio_parent_excl_core", "interior_vs_other_parent", "interior")]["cond_concordance"]))

    w2 = 0.25
    ax2.bar(gx - w2, int_v, width=w2, color="#08519c", label="Interior contains_scale (shared / tx parent)")
    ax2.bar(gx, flk_v, width=w2, color="#6baed6", label="Flank short_ld (shared / tx parent)")
    ax2.bar(gx + w2, [v if np.isfinite(v) else 0.0 for v in uns_v], width=w2, color="#bdbdbd", label="Unshared core / non-tx parent control")
    ax2.set_xticks(gx)
    ax2.set_xticklabels([g[0] for g in groups] + ["Trio Copy\n(Tx vs Other)"], fontsize=8.3)
    ax2.set_ylim(0, 0.42)
    ax2.set_ylabel("Conditional short_ld concordance (cf ≥ 0.50)")
    ax2.set_title("B. Cross-Scale ibd_clade Interior vs. Flanking Integrity")
    ax2.grid(axis="y", alpha=0.25)
    ax2.legend(loc="upper right", fontsize=7.5, frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(FIGS / "fig2_biography_dissolution_and_cross_scale.png", dpi=200)
    fig.savefig(FIGS / "fig2_biography_dissolution_and_cross_scale.pdf")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    print("Wrote figures to", FIGS)
