#!/usr/bin/env python3
"""Generate publication-quality 4-panel summary figure for Study 92."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
import numpy as np


def read_tsv(path: Path) -> list[dict[str, str]]:
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    root = Path(__file__).resolve().parent
    out_dir = root / "outputs"
    fig_dir = root / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    summary = json.loads((out_dir / "probe_summary.json").read_text(encoding="utf-8"))
    branch_rows = {r["id"]: r for r in read_tsv(out_dir / "probe1_branch_profiles.tsv")}
    decay_rows = read_tsv(out_dir / "probe1_flanking_decay.tsv")
    poo_rows = read_tsv(out_dir / "probe2_parent_of_origin_benchmark.tsv")
    cascade_rows = read_tsv(out_dir / "probe3_calibration_cascade.tsv")

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 9.0,
        "axes.titlesize": 10.2,
        "axes.titleweight": "bold",
        "axes.edgecolor": "#444444",
        "axes.linewidth": 0.8,
        "xtick.color": "#222222",
        "ytick.color": "#222222",
    })

    fig = plt.figure(figsize=(16.0, 11.4))
    fig.patch.set_facecolor("white")
    outer = GridSpec(2, 2, figure=fig, width_ratios=[1.08, 1.0], height_ratios=[1.06, 1.0], wspace=0.28, hspace=0.38)

    # =========================================================================
    # Panel A: Held-out branch-specific survival across 12 contrasting deep loci
    # =========================================================================
    ax_a = fig.add_subplot(outer[0, 0])
    selected = [
        # HG-specialist (4)
        ("core_8873483ad3124a05ece9", "chr2:53.9 Mb (HG)"),
        ("core_96b4995811d8283a7219", "chr11:4.1 Mb (HG)"),
        ("core_6de54c3ade99af5dc354", "chr10:26.2 Mb (HG)"),
        ("core_0fd7f064377a0328f7c5", "chr20:3.4 Mb (HG)"),
        # Anatolia / Caucasus / Early Farmer-specialist (4)
        ("core_ad922023da8c5c090b57", "chr5:159.0 Mb (Anat)"),
        ("core_16affd1c0a507a092d2c", "chr2:118.4 Mb (Anat/Cauc)"),
        ("core_f4cef619e449c083c9a2", "chr20:40.6 Mb (Anat/Neo)"),
        ("core_e7d3be93c41f90cc7e92", "chr8:132.6 Mb (Buffa/Anat)"),
        # East Asia / Americas-specialist (4)
        ("core_ec04b46b4744ae779117", "chr3:31.5 Mb (EAsia/Pac)"),
        ("core_172027039b9131e9b91f", "chr2:130.0 Mb (Amer/EAsia)"),
        ("core_e47f21aebd1a901bd6d0", "chr8:127.8 Mb (Amer/EAsia)"),
        ("core_87c727c86ad159491e86", "chr3:4.6 Mb (EAsia/Sib)"),
    ]
    branches = [
        ("held_SubSaharan_Africa", "SSA\n(outgroup)"),
        ("held_Europe_Paleo_Meso_HG", "Eur\nHG"),
        ("held_Anatolia_Levant_Iran_Early", "Anat/\nLev"),
        ("held_Europe_Neolithic_CA", "Eur\nNeo"),
        ("held_Steppe_Pontic_Volga_BA", "Steppe\nBA"),
        ("held_South_Caucasus_Early", "S.\nCauc"),
        ("held_Siberia_Early", "Sib-\neria"),
        ("held_East_SE_Asia_Early", "E/SE\nAsia"),
        ("held_Americas_All", "Amer-\nicas"),
    ]
    mat = np.zeros((len(selected), len(branches)), dtype=float)
    ylabels = []
    for i, (cid, short_lbl) in enumerate(selected):
        row = branch_rows[cid]
        rho = float(row["cat_vs_held_spearman_rho"])
        ylabels.append(f"{short_lbl}  ρ={rho:.2f}")
        for j, (col, _) in enumerate(branches):
            mat[i, j] = 100.0 * float(row[col])

    im = ax_a.imshow(mat, aspect="auto", cmap="YlGnBu", vmin=0.0, vmax=26.0)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            if val >= 0.5:
                txt = f"{val:.0f}" if val >= 9.95 else f"{val:.1f}"
                col_txt = "white" if val >= 14.0 else "#1a1a1a"
                wt = "bold" if val >= 8.0 else "normal"
                ax_a.text(j, i, txt, ha="center", va="center", fontsize=7.6, color=col_txt, fontweight=wt)
            else:
                ax_a.text(j, i, "·", ha="center", va="center", fontsize=9.0, color="#aaaaaa")

    ax_a.axvline(0.5, color="white", linewidth=2.4)
    ax_a.axhline(3.5, color="white", linewidth=2.2)
    ax_a.axhline(7.5, color="white", linewidth=2.2)
    ax_a.set_xticks(np.arange(len(branches)))
    ax_a.set_xticklabels([lbl for _, lbl in branches], fontsize=8.0)
    ax_a.set_yticks(np.arange(len(selected)))
    ax_a.set_yticklabels(ylabels, fontsize=8.0)
    ax_a.set_title("A. Probe 1a: Held-Out Early-Branch Survival (π_EM, %)", pad=22)
    ax_a.text(
        0.5, 1.012,
        "30/31 indep. deep loci replicate catalog vs. held-out ranks (median ρ = +0.71, p = 1e-6); no uniform Anat−HG bias (p = 0.65)",
        transform=ax_a.transAxes, ha="center", va="bottom", fontsize=7.8, color="#444444", style="italic",
    )
    cbar = fig.colorbar(im, ax=ax_a, fraction=0.032, pad=0.02)
    cbar.set_label("Held-out π_EM (%)", fontsize=8.2)
    cbar.ax.tick_params(labelsize=7.8)

    # =========================================================================
    # Panel B: Cold-spot suppression (B1) + Flanking haplotype decay (B2)
    # =========================================================================
    gs_b = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0, 1], width_ratios=[0.92, 1.08], wspace=0.42)

    # B1: Observed vs matched-null recombination rate
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    cs_deep = summary["probe1"]["coldspot_deep"]
    cs_reg = summary["probe1"]["coldspot_reg"]
    x_b1 = np.arange(2)
    w_b1 = 0.34
    obs_vals = [cs_deep["obs_median_cluster_cm_per_mb"], cs_reg["obs_median_cluster_cm_per_mb"]]
    null_vals = [cs_deep["null_median_cluster_cm_per_mb"], cs_reg["null_median_cluster_cm_per_mb"]]
    ax_b1.bar(x_b1 - w_b1 / 2, obs_vals, width=w_b1, color="#5e3c99", label="Observed median")
    ax_b1.bar(x_b1 + w_b1 / 2, null_vals, width=w_b1, color="#bdbdbd", edgecolor="#555555", linewidth=0.6, label="Matched null (1,000×)")
    for i, (ov, nv) in enumerate(zip(obs_vals, null_vals)):
        ax_b1.text(x_b1[i] - w_b1 / 2, ov + 0.04, f"{ov:.2f}", ha="center", va="bottom", fontsize=8.2, fontweight="bold", color="#3f236b")
        ax_b1.text(x_b1[i] + w_b1 / 2, nv + 0.04, f"{nv:.2f}", ha="center", va="bottom", fontsize=8.2, color="#444444")
    ax_b1.text(0, 1.30, "3.2× lower\np = 0.001\n0/31 sweeps\n(±250 kb)", ha="center", va="bottom", fontsize=7.2, color="#3f236b",
               bbox={"boxstyle": "round,pad=0.22", "facecolor": "#f3effa", "edgecolor": "#c7b8e0", "lw": 0.7})
    ax_b1.text(1, 1.30, "1.4× lower\np = 0.019\n0/29 sweeps\n(±100 kb)", ha="center", va="bottom", fontsize=7.2, color="#444444",
               bbox={"boxstyle": "round,pad=0.22", "facecolor": "#f5f5f5", "edgecolor": "#cccccc", "lw": 0.7})
    ax_b1.set_xticks(x_b1)
    ax_b1.set_xticklabels(["Deep cores\n(31 indep.)", "Regional ext.\n(29 indep.)"], fontsize=8.4)
    ax_b1.set_ylabel("Median internal rate (cM/Mb)")
    ax_b1.set_ylim(0, 2.02)
    ax_b1.set_title("B1. Cold-Spot Physics")
    ax_b1.spines["top"].set_visible(False)
    ax_b1.spines["right"].set_visible(False)
    ax_b1.legend(loc="upper right", frameon=False, fontsize=7.6)

    # B2: Flanking allele-agreement decay
    ax_b2 = fig.add_subplot(gs_b[0, 1])
    shells = ["0.005_0.05cM", "0.05_0.25cM", "0.25_1.0cM"]
    shell_labels = ["0.005–0.05\ncM", "0.05–0.25\ncM", "0.25–1.0\ncM"]
    xs_sh = np.arange(len(shells))
    decay_map = {(r["contrast"], r["shell"]): r for r in decay_rows}
    for contrast, label, color, marker, dx in [
        ("Europe_x_Europe_heldout", "Europe × Europe carriers", "#1b7837", "o", -0.07),
        ("SSA_x_Europe_heldout", "SSA × Europe carriers", "#762a83", "s", +0.07),
    ]:
        means = [float(decay_map[(contrast, s)]["mean_excess_pp"]) for s in shells]
        ses = [float(decay_map[(contrast, s)]["se_pp"]) for s in shells]
        ax_b2.errorbar(xs_sh + dx, means, yerr=ses, marker=marker, markersize=6.2, linewidth=1.6,
                       capsize=3.5, color=color, label=label)
    ax_b2.axhline(0.0, color="#777777", linestyle="--", linewidth=0.9)
    ax_b2.annotate("+1.34 pp\n(16/24 pos.,\np = 0.026)", xy=(-0.07, 1.34), xytext=(0.45, 1.80),
                   arrowprops={"arrowstyle": "->", "color": "#1b7837", "lw": 0.9},
                   fontsize=7.6, color="#1b7837", fontweight="bold")
    ax_b2.annotate("SSA×Eur null\neven at 0.005 cM", xy=(0.07, -0.53), xytext=(0.55, -1.65),
                   arrowprops={"arrowstyle": "->", "color": "#762a83", "lw": 0.9},
                   fontsize=7.6, color="#762a83")
    ax_b2.set_xticks(xs_sh)
    ax_b2.set_xticklabels(shell_labels, fontsize=8.3)
    ax_b2.set_ylabel("Excess agreement vs. 5–10 cM (pp)")
    ax_b2.set_ylim(-2.1, 2.75)
    ax_b2.set_title("B2. Flanking Decay Outside Core")
    ax_b2.spines["top"].set_visible(False)
    ax_b2.spines["right"].set_visible(False)
    ax_b2.legend(loc="upper right", frameon=False, fontsize=7.6)

    # =========================================================================
    # Panel C: Parent-of-Origin yield (C1) & Synthetic Error Resistance (C2)
    # =========================================================================
    gs_c = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1, 0], width_ratios=[0.95, 1.05], wspace=0.40)
    poo_map = {(r["marker_set"], float(r["error_rate"])): r for r in poo_rows}

    # C1: Clean parent-of-origin yield per locus
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    c1_sets = [
        ("deep43_independent_loci", "Deep cores\n(31 indep.)", "#5e3c99"),
        ("s73_tier1_123", "Study 73 Tier-1\n(123 loci)", "#2b83ba"),
        ("reg58_independent_loci", "Regional ext.\n(29 indep.)", "#1b7837"),
    ]
    y_c1 = np.arange(len(c1_sets))
    vals_c1 = [float(poo_map[(k, 0.0)]["labeled_per_locus"]) for k, _, _ in c1_sets]
    pct_ch = [float(poo_map[(k, 0.0)]["pct_children_ge1"]) for k, _, _ in c1_sets]
    tot_lbl = [int(float(poo_map[(k, 0.0)]["labeled_total"])) for k, _, _ in c1_sets]
    bars = ax_c1.barh(y_c1, vals_c1, height=0.52, color=[c for _, _, c in c1_sets], edgecolor="white")
    for i, (v, pc, tl) in enumerate(zip(vals_c1, pct_ch, tot_lbl)):
        ax_c1.text(v + 0.04, y_c1[i], f"{v:.2f} / locus\n({tl} labels; {pc:.1f}% trios)",
                   va="center", ha="left", fontsize=7.9, color="#222222", fontweight="bold" if i == 0 else "normal")
    ax_c1.set_yticks(y_c1)
    ax_c1.set_yticklabels([lbl for _, lbl, _ in c1_sets], fontsize=8.4)
    ax_c1.invert_yaxis()
    ax_c1.set_xlim(0, 2.55)
    ax_c1.set_xlabel("Unique parent-of-origin labels per locus")
    ax_c1.set_title("C1. Probe 2b: Trio Yield (140 Trios)")
    ax_c1.spines["top"].set_visible(False)
    ax_c1.spines["right"].set_visible(False)
    ax_c1.text(0.98, 0.34, "5.7× per locus vs. S73 Tier-1\n18.7× per locus vs. reg58",
               transform=ax_c1.transAxes, ha="right", va="center", fontsize=7.6, color="#3f236b",
               bbox={"boxstyle": "round,pad=0.28", "facecolor": "#f3effa", "edgecolor": "#c7b8e0", "lw": 0.7})

    # C2: T0 false child-call rate under 0%, 1%, 2% synthetic base-call error
    ax_c2 = fig.add_subplot(gs_c[0, 1])
    errs = [0.0, 0.01, 0.02]
    err_pct = [0.0, 1.0, 2.0]
    t0_deep = [100.0 * float(poo_map[("deep43_independent_loci", e)]["T0_num_avg"]) / float(poo_map[("deep43_independent_loci", e)]["T0_den_avg"]) for e in errs]
    t0_snp = [100.0 * float(poo_map[("best_single_snp_indep", e)]["T0_num_avg"]) / float(poo_map[("best_single_snp_indep", e)]["T0_den_avg"]) for e in errs]
    drop_deep = [100.0 * float(poo_map[("deep43_independent_loci", e)]["dropout_share"]) for e in errs]
    drop_snp = [100.0 * float(poo_map[("best_single_snp_indep", e)]["dropout_share"]) for e in errs]

    ax_c2.plot(err_pct, t0_snp, marker="s", markersize=6.5, linewidth=2.0, color="#d95f02", label="Matched single SNP (31)")
    ax_c2.plot(err_pct, t0_deep, marker="o", markersize=6.5, linewidth=2.0, color="#5e3c99", label="Deep multi-SNP core (31)")
    for xp, yd, ys in zip(err_pct, t0_deep, t0_snp):
        ratio = ys / yd
        ax_c2.text(xp, ys + 0.16, f"{ys:.2f}%", ha="center", va="bottom", fontsize=8.0, color="#a64300", fontweight="bold")
        ax_c2.text(xp, yd + 0.15, f"{yd:.2f}%", ha="center", va="bottom", fontsize=8.0, color="#3f236b", fontweight="bold")
        mid_y = 0.5 * (yd + ys)
        ax_c2.annotate("", xy=(xp, ys - 0.12), xytext=(xp, yd + 0.42),
                       arrowprops={"arrowstyle": "<->", "color": "#888888", "lw": 0.8, "ls": ":"})
        ax_c2.text(xp + 0.08, mid_y, f"{ratio:.1f}×", ha="left", va="center", fontsize=7.8, color="#444444", fontweight="bold")

    ax_c2.set_xticks(err_pct)
    ax_c2.set_xticklabels(["0%\n(clean)", "1%\nerror", "2%\nerror"], fontsize=8.4)
    ax_c2.set_xlim(-0.28, 2.48)
    ax_c2.set_ylim(0, 4.75)
    ax_c2.set_ylabel("T0 false child-call rate (%)")
    ax_c2.set_title("C2. Single-SNP vs. Core Error Resistance")
    ax_c2.spines["top"].set_visible(False)
    ax_c2.spines["right"].set_visible(False)
    ax_c2.legend(loc="upper left", frameon=False, fontsize=7.8)
    ax_c2.text(
        0.03, 0.72,
        f"Parent dropout (0%→2%):\nDeep core: {drop_deep[0]:.1f}%→{drop_deep[2]:.1f}%\nSingle SNP: {drop_snp[0]:.1f}%→{drop_snp[2]:.1f}%",
        transform=ax_c2.transAxes, fontsize=7.4, color="#333333",
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#fafafa", "edgecolor": "#d0d0d0", "lw": 0.7},
    )

    # =========================================================================
    # Panel D: Calibration Cascade FPR vs TPR (D1) + Imputation Bias (D2)
    # =========================================================================
    gs_d = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1, 1], width_ratios=[1.40, 0.90], wspace=0.40)

    # D1: Six-rule cascade
    ax_d1 = fig.add_subplot(gs_d[0, 0])
    rule_labels = {
        "R1_naive_we_persistence_4kyr": "R1. WE ≥4 kyr",
        "R2a_naive_europe_ge50pct": "R2a. Eur ≥50%",
        "R2b_naive_europe_ge70pct": "R2b. Eur ≥70%",
        "R3_naive_early_to_late_europe": "R3. Early→Late",
        "R4_regional_em_no_ooa_no_prelgm": "R4. EM only",
        "R5_regional_em_plus_prelgm_only": "R5. EM+pre-LGM",
        "R6_full_calibrated_cascade": "R6. Full (+OOA)",
    }
    y_d1 = np.arange(len(cascade_rows))
    h_d1 = 0.36
    fpr_vals = [float(r["deep43_indep_pct"]) for r in cascade_rows]
    tpr_vals = [float(r["reg58_indep_pct"]) for r in cascade_rows]
    ax_d1.barh(y_d1 - h_d1 / 2, fpr_vals, height=h_d1, color="#d73027", alpha=0.88, label="Deep decoy FPR (31 indep.)")
    ax_d1.barh(y_d1 + h_d1 / 2, tpr_vals, height=h_d1, color="#1b7837", alpha=0.88, label="Regional ext. TPR (29 indep.)")
    for i, (fp, tp) in enumerate(zip(fpr_vals, tpr_vals)):
        ax_d1.text(fp + 1.8, y_d1[i] - h_d1 / 2, f"{fp:.0f}%", va="center", ha="left", fontsize=7.6, color="#a50f15", fontweight="bold")
        ax_d1.text(tp + 1.8, y_d1[i] + h_d1 / 2, f"{tp:.0f}%", va="center", ha="left", fontsize=7.6, color="#1b7837")
    ax_d1.set_yticks(y_d1)
    ax_d1.set_yticklabels([rule_labels[r["rule"]] for r in cascade_rows], fontsize=8.0)
    ax_d1.invert_yaxis()
    ax_d1.set_xlim(0, 120)
    ax_d1.set_xlabel("Passing share (%)")
    ax_d1.set_title("D1. Probe 3a: Regional Calibration Cascade")
    ax_d1.spines["top"].set_visible(False)
    ax_d1.spines["right"].set_visible(False)
    ax_d1.legend(loc="lower center", bbox_to_anchor=(0.48, -0.27), ncol=1, frameon=False, fontsize=7.8)

    # D2: GLIMPSE2 & Modern-phase recovery bias
    ax_d2 = fig.add_subplot(gs_d[0, 1])
    imp = summary["probe3"]["imputation_and_phase_bias"]
    x_d2 = np.arange(2)
    w_d2 = 0.34
    deep_imp = [imp["deep43_indep_glimpse2_pct"], 100.0 * 18.0 / 31.0]
    reg_imp = [imp["reg58_indep_glimpse2_pct"], 0.0]
    ax_d2.bar(x_d2 - w_d2 / 2, deep_imp, width=w_d2, color="#5e3c99", label="Deep (31 indep.)")
    ax_d2.bar(x_d2 + w_d2 / 2, reg_imp, width=w_d2, color="#1b7837", label="Reg. ext. (29 indep.)")
    ax_d2.text(0 - w_d2 / 2, deep_imp[0] + 1.8, "16/31\n(52%)", ha="center", va="bottom", fontsize=7.5, color="#3f236b", fontweight="bold")
    ax_d2.text(0 + w_d2 / 2 + 0.05, 2.0, "0/29\n(0%)", ha="center", va="bottom", fontsize=7.5, color="#1b7837", fontweight="bold")
    ax_d2.text(1 - w_d2 / 2, deep_imp[1] + 1.8, "18/31\n(58%)", ha="center", va="bottom", fontsize=7.5, color="#3f236b", fontweight="bold")
    ax_d2.text(1 + w_d2 / 2 + 0.05, 2.0, "0/29\n(0%)", ha="center", va="bottom", fontsize=7.5, color="#1b7837", fontweight="bold")
    ax_d2.text(0.5, 76, "Fisher p = 2e-6\n(GLIMPSE2) & <1e-6\n(modern phase)", ha="center", va="bottom", fontsize=7.4, color="#333333",
               bbox={"boxstyle": "round,pad=0.25", "facecolor": "#f5f5f5", "edgecolor": "#cccccc", "lw": 0.7})
    ax_d2.set_xticks(x_d2)
    ax_d2.set_xticklabels(["GLIMPSE2\n(33 aDNA)", "Modern\nphased"], fontsize=8.3)
    ax_d2.set_ylim(0, 98)
    ax_d2.set_ylabel("Loci recovered (%)")
    ax_d2.set_title("D2. Imputation Bias")
    ax_d2.spines["top"].set_visible(False)
    ax_d2.spines["right"].set_visible(False)
    ax_d2.legend(loc="lower center", bbox_to_anchor=(0.48, -0.27), ncol=1, frameon=False, fontsize=7.8)

    fig.savefig(fig_dir / "deep_core_probes.png", dpi=220, bbox_inches="tight")
    fig.savefig(fig_dir / "deep_core_probes.pdf", bbox_inches="tight")
    print("Saved figures/deep_core_probes.{png,pdf}")


if __name__ == "__main__":
    main()
