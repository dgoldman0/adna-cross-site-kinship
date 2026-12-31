#!/usr/bin/env python3
"""Generate publication-quality summary figure for Study 91 (Modules A and B)."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main() -> None:
    root = Path(__file__).resolve().parent
    out_dir = root / "outputs"
    fig_dir = root / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    summary = json.loads((out_dir / "triage_summary.json").read_text(encoding="utf-8"))
    with open(out_dir / "core_triage.tsv", encoding="utf-8") as f:
        triage_rows = list(csv.DictReader(f, delimiter="\t"))
    with open(out_dir / "late_branch_feasibility.tsv", encoding="utf-8") as f:
        branch_rows = list(csv.DictReader(f, delimiter="\t"))
    with open(out_dir / "family_phasing_feasibility.tsv", encoding="utf-8") as f:
        fam_rows = list(csv.DictReader(f, delimiter="\t"))

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.edgecolor": "#444444",
        "axes.linewidth": 0.8,
        "xtick.color": "#333333",
        "ytick.color": "#333333",
    })

    fig, axes = plt.subplots(1, 3, figsize=(16.2, 4.9), gridspec_kw={"width_ratios": [1.05, 1.15, 1.05]})
    fig.patch.set_facecolor("white")

    # --- Panel A: Study 73 primary class composition across the three definition groups ---
    ax = axes[0]
    adm = [r for r in triage_rows if r["definition_set"] == "admitted_core"]
    res10 = [r for r in adm if int(r["diploid_direct_unambig"]) > 0 or int(r["diploid_family_copies"]) > 0]
    ext = [r for r in triage_rows if r["definition_set"] == "pair_extension"]

    groups = [
        f"Admitted cores\n(n = {len(adm)})",
        f"Diploid/family\nresolved (n = {len(res10)})",
        f"Diploid pair\nextensions (n = {len(ext)})",
    ]
    cls_order = [
        ("regional_lineage_marker", "Regional lineage marker", "#1b7837"),
        ("pan_continental_diffuse", "Pan-continental diffuse", "#e08214"),
        ("deep_ooa_or_pre_lgm", "Deep OOA / pre-LGM", "#5e3c99"),
    ]
    y_pos = np.arange(len(groups))
    lefts = np.zeros(len(groups))
    for key, label, color in cls_order:
        counts = np.array([
            sum(r["primary_class"] == key for r in adm),
            sum(r["primary_class"] == key for r in res10),
            sum(r["primary_class"] == key for r in ext),
        ], dtype=float)
        totals = np.array([len(adm), len(res10), len(ext)], dtype=float)
        pcts = 100.0 * counts / totals
        bars = ax.barh(y_pos, pcts, left=lefts, height=0.55, color=color, edgecolor="white", linewidth=0.8, label=label)
        for j, (pct, cnt) in enumerate(zip(pcts, counts)):
            mid = lefts[j] + pct / 2.0
            if pct >= 12.0:
                ax.text(mid, y_pos[j], f"{int(cnt)}\n({pct:.0f}%)",
                        ha="center", va="center", color="white", fontsize=8.5, fontweight="bold")
            elif cnt > 0:
                offset = -0.37 if key == "pan_continental_diffuse" else 0.37
                ax.text(mid, y_pos[j] + offset, f"{int(cnt)}",
                        ha="center", va="center", color=color, fontsize=8.2, fontweight="bold")
        lefts += pcts

    ax.set_yticks(y_pos)
    ax.set_yticklabels(groups)
    ax.invert_yaxis()
    ax.set_xlim(0, 102)
    ax.set_ylim(len(groups) - 0.35, -0.65)
    ax.set_xlabel("Share of definitions (%)")
    ax.set_title("A. Study 73 Population Triage")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower center", bbox_to_anchor=(0.48, -0.33), ncol=1, frameon=False, fontsize=8.5)

    # --- Panel B: Late-period (>=1 CE) branch feasibility across 50 comparisons ---
    ax = axes[1]
    mod_br = [r for r in branch_rows if r["primary_modern"] == "1"]
    adm_br = [r for r in branch_rows if r["admitted_core"] == "1"]
    status_groups = [
        ("viable_with_fit_components", "Viable with\nfit components", "#1b7837"),
        ("viable_internal_re_measurement", "Viable\n(catalog only)", "#5aae61"),
        ("missing_tags_need_bam", "Viable if missing\ntags resolve", "#2166ac"),
        ("one_state_only", "One branch\nstate only", "#d95f02"),
        ("underpowered_late_counts", "Underpowered\nlate counts", "#999999"),
        ("zero_late_carriers", "Zero late\nhigh-depth", "#4d4d4d"),
    ]

    def _map_status(s: str) -> str:
        return "one_state_only" if s.startswith("one_state_only") else s

    x = np.arange(len(status_groups))
    w = 0.36
    c_mod = [sum(_map_status(r["feasibility_status"]) == k for r in mod_br) for k, _, _ in status_groups]
    c_adm = [sum(_map_status(r["feasibility_status"]) == k for r in adm_br) for k, _, _ in status_groups]
    ax.barh(x - w / 2, c_mod, height=w, color="#2b83ba", label=f"Modern branches (n = {len(mod_br)})")
    ax.barh(x + w / 2, c_adm, height=w, color="#abdda4", edgecolor="#333333", linewidth=0.5, label=f"Admitted-core branches (n = {len(adm_br)})")
    for i, (cm, ca) in enumerate(zip(c_mod, c_adm)):
        if cm > 0:
            ax.text(cm + 0.4, x[i] - w / 2, str(cm), va="center", ha="left", fontsize=8.5, color="#1d5b82", fontweight="bold")
        if ca > 0:
            ax.text(ca + 0.4, x[i] + w / 2, str(ca), va="center", ha="left", fontsize=8.5, color="#2b6b2f", fontweight="bold")
    ax.set_yticks(x)
    ax.set_yticklabels([lbl for _, lbl, _ in status_groups], fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlim(0, max(c_mod + c_adm) + 4)
    ax.set_xlabel("Branch comparisons (count)")
    ax.set_title("B. Post-1 CE Branch Continuity Feasibility")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower center", bbox_to_anchor=(0.45, -0.30), ncol=1, frameon=False, fontsize=8.5)

    # --- Panel C: Nuclear-family minimum member depth vs. diploid DP>=6 callability ---
    ax = axes[2]
    fams_cov = [r for r in fam_rows if r["min_cov"] != "" and float(r["min_cov"]) >= 1.0]
    post_f = [r for r in fams_cov if r["era_bucket"] == "post1000bce"]
    pre_f = [r for r in fams_cov if r["era_bucket"] == "pre1000bce"]

    xs_curve = np.linspace(1.0, 13.0, 200)
    from run_triage import poisson_ge
    ys_curve = [100.0 * poisson_ge(6, xv) for xv in xs_curve]
    ax.plot(xs_curve, ys_curve, color="#bbbbbb", linestyle="--", linewidth=1.2, zorder=1, label="Poisson P(DP ≥ 6)")

    ax.scatter(
        [float(r["min_cov"]) for r in post_f],
        [100.0 * float(r["p_dp_ge6_at_min_cov"]) for r in post_f],
        s=[28 + 14 * (int(r["n_adm_strong_cores"]) + int(r["n_branch_strong_cores"])) for r in post_f],
        color="#d95f02", edgecolor="#333333", linewidth=0.6, alpha=0.88, zorder=3,
        label=f"Post-1000 BCE families (n = {len(post_f)})",
    )
    ax.scatter(
        [float(r["min_cov"]) for r in pre_f],
        [100.0 * float(r["p_dp_ge6_at_min_cov"]) for r in pre_f],
        s=[28 + 14 * (int(r["n_adm_strong_cores"]) + int(r["n_branch_strong_cores"])) for r in pre_f],
        color="#386cb0", edgecolor="#333333", linewidth=0.6, alpha=0.88, zorder=3,
        label=f"Pre-1000 BCE families (n = {len(pre_f)})",
    )
    ax.annotate("Karasuk-3\n(12.2×, −2651)", xy=(12.18, 98.2), xytext=(4.8, 86),
                arrowprops={"arrowstyle": "->", "color": "#386cb0", "lw": 0.9}, fontsize=8, color="#1f497d")
    ax.annotate("Rákóczifalva\nRKC031/32 (5.7×, 736 CE)", xy=(5.73, 51.0), xytext=(5.9, 28),
                arrowprops={"arrowstyle": "->", "color": "#d95f02", "lw": 0.9}, fontsize=8, color="#a64300")
    ax.annotate("Polgár-Basatanya\n(4.0×, −4175)", xy=(3.98, 21.2), xytext=(5.6, 8),
                arrowprops={"arrowstyle": "->", "color": "#386cb0", "lw": 0.9}, fontsize=8, color="#1f497d")
    ax.axvline(2.0, color="#888888", linestyle=":", linewidth=0.9)
    ax.text(2.15, 92, "2× gate", fontsize=7.8, color="#666666")
    ax.set_xlim(0.8, 13.2)
    ax.set_ylim(-3, 106)
    ax.set_xlabel("Lowest-depth family member (× on 1.15M)")
    ax.set_ylabel("Per-site P(DP ≥ 6) in lowest member (%)")
    ax.set_title("C. Two-Parent Nuclear Family Depth")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower center", bbox_to_anchor=(0.48, -0.33), ncol=1, frameon=False, fontsize=8.2)

    plt.tight_layout()
    plt.subplots_adjust(bottom=0.25, wspace=0.52)
    fig.savefig(fig_dir / "triage_and_feasibility.png", dpi=220, bbox_inches="tight")
    fig.savefig(fig_dir / "triage_and_feasibility.pdf", bbox_inches="tight")
    print("Saved figures/triage_and_feasibility.{png,pdf}")


if __name__ == "__main__":
    main()
