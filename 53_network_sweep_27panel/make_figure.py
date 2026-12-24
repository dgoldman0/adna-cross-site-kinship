#!/usr/bin/env python3
"""Build summary figure for Study 53 (53_network_sweep_27panel)."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def main() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.titlesize": 9.5,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    val = list(csv.DictReader((OUT / "cross_panel_validated.tsv").open(encoding="utf-8"), delimiter="\t"))
    pcounts = list(csv.DictReader((OUT / "lineage_panel_counts.tsv").open(encoding="utf-8"), delimiter="\t"))

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.7), dpi=220)

    # Panel A: Registry growth across network sweeps (Studies 27, 46, 49, 53)
    ax = axes[0]
    labels = ["Study 27\n(5 panels)", "Study 46\n(19 panels)", "Study 49\n(22 panels)", "Study 53\n(27 panels)"]
    x = np.arange(len(labels))
    w = 0.26
    profiles = [837, 6088, 6463, 8180]
    screened = [0, 5898, 6273, 8173]
    projected = [0, 5590, 5988, 7865]
    b1 = ax.bar(x - w, profiles, w, label="Merged historical profiles", color="#2B5C8F")
    b2 = ax.bar(x, screened, w, label="Autosomal sweep profiles", color="#4C9A73")
    b3 = ax.bar(x + w, projected, w, label="Projected Y/mt placements", color="#D9822B")
    for bi, bars in enumerate((b1, b2, b3)):
        for bar in bars:
            h = bar.get_height()
            if h > 0:
                dy = 280 if (bi == 0 and h > 7000) else 120
                ax.text(bar.get_x() + bar.get_width() / 2, h + dy, f"{int(h):,}",
                        ha="center", va="bottom", fontsize=5.8)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.8)
    ax.set_ylim(0, 10200)
    ax.set_ylabel("Count")
    ax.set_title("A. Registry & Sweep Growth (99.9% Coverage)")
    ax.legend(frameon=False, fontsize=7.2, loc="upper left")
    ax.grid(axis="y", linestyle=":", alpha=0.4)

    # Panel B: Stage-2 separation of the 99 triaged cross-panel pairs
    ax = axes[1]
    palette = {
        "known_validated_cross_panel_bridge": ("#1B7837", "o", 52, "Known validated Steppe/Danube bridges (15)"),
        "known_diachronic_uralic_haplotype": ("#2166AC", "D", 44, "Diachronic Uralic / localized chr1 audit (2)"),
        "known_steppe_localized_chr1_audit": ("#2166AC", "D", 44, None),
        "ancestry_polynesian_botocudo_0cm_ibd": ("#D95F02", "^", 40, "Bot17.SG × Oceania ancestry (9; 0 cM 4-way)"),
        "diachronic_ancient_maghreb_0cm_ibd": ("#7570B3", "s", 26, "Ancient Maghreb × Med/Iberia (45; 0 cM)"),
        "diachronic_drift_americas_0cm_ibd": ("#B07AA1", "v", 26, "Sumidouro/Yaghan × Eurasia (25; 0 cM)"),
        "unrelated_background_0cm_ibd": ("#888888", "x", 34, "Other unrelated / dual-exact (3; 0 cM)"),
    }
    seen_lbl = set()
    for r in val:
        cls = r["classification"]
        col, mk, sz, lbl = palette[cls]
        use_lbl = lbl if (lbl and lbl not in seen_lbl) else None
        if use_lbl:
            seen_lbl.add(lbl)
        xval = float(r["gk_llr_tv"])
        yval = max(float(r["total_4way_cm"]), float(r["pm_tv_total12"]))
        ax.scatter(xval, yval, c=col, marker=mk, s=sz, alpha=0.86, edgecolors="black" if mk != "x" else None,
                   linewidths=0.45, label=use_lbl, zorder=4 if cls.startswith("known") else 2)

    # Annotate top bridges & Bot17 illustrative outlier
    ann = {
        ("BRE025.AG", "I0563.AG"): ("BRE025×I0563\n(448 cM 4w)", (6, -6)),
        ("ESZ001.AG", "KOT002"): ("ESZ001×KOT002\n(341 cM 4w)", (-66, 8)),
        ("BRE024.AG", "I0562.AG"): ("BRE024×I0562\n(324 cM 4w)", (-58, -28)),
        ("OFU-168_MNT", "TMH-509.SG"): ("OFU-168×TMH-509\n(141 cM pm_tv)", (6, 8)),
        ("CGG_2_021922.SG", "KDS-138_MNT"): ("KDS-138×CGG_2\n(155 cM pm_tv)", (6, 4)),
        ("Bot17.SG", "TAP003.AG"): ("Bot17×TAP003\n(0 cM IBD)", (5, 10)),
    }
    for r in val:
        pk = tuple(sorted((r["a"], r["b"])))
        if pk in ann:
            txt, (dx, dy) = ann[pk]
            xval = float(r["gk_llr_tv"])
            yval = max(float(r["total_4way_cm"]), float(r["pm_tv_total12"]))
            ax.annotate(txt, (xval, yval), xytext=(dx, dy), textcoords="offset points",
                        fontsize=6.3, arrowprops=dict(arrowstyle="-", lw=0.5, color="#444444"))

    ax.set_xlabel("Genetic Kinship TV LLR (nearest-30 peers)")
    ax.set_ylabel("Max(4-way pHMM cM, pedigree_model TV cM)")
    ax.set_title("B. Stage-2 Audit of All 99 Cross-Panel Targets")
    ax.set_xlim(-3, 106)
    ax.set_ylim(-20, 560)
    ax.legend(frameon=False, fontsize=6.4, loc="upper left")
    ax.grid(linestyle=":", alpha=0.4)

    # Panel C: Top 12 new-panel exact <=180 yr cross-panel lineage pairs
    ax = axes[2]
    new_panels = {"oceania_isea", "americas", "sarmatian_wielbark", "kazakh_elite_nomads", "swahili_coast"}
    new_pc = [
        r for r in pcounts
        if (set(r["panels_1"].split(",")) | set(r["panels_2"].split(","))) & new_panels
    ][:12]
    new_pc.reverse()
    y = np.arange(len(new_pc))
    ex_y = [int(r["exact_Y"]) for r in new_pc]
    ex_mt = [int(r["exact_mt"]) for r in new_pc]
    ylabs = [f"{r['panels_1']} × {r['panels_2']}".replace("carpathian_migration", "carpathian")
             .replace("iron_age_nw_europe", "ia_nw_eur")
             .replace("sarmatian_wielbark", "sarmatian_wiel")
             .replace("medieval_nw_europe", "med_nw_eur")
             .replace("medieval_mediterranean", "med_med")
             .replace("kazakh_elite_nomads", "kz_nomads") for r in new_pc]
    ax.barh(y, ex_y, color="#2B5C8F", label="Exact Y (incl. crosswalk)")
    ax.barh(y, ex_mt, left=ex_y, color="#E07A5F", label="Exact mtDNA")
    for yi, (yv, mv) in enumerate(zip(ex_y, ex_mt)):
        ax.text(yv + mv + 3, yi, f"{yv + mv}", va="center", fontsize=6.7)
    ax.set_yticks(y)
    ax.set_yticklabels(ylabs, fontsize=6.8)
    ax.set_xlabel("Exact <=180 yr cross-panel lineage matches")
    ax.set_title("C. Top New-Panel Uniparental Contacts")
    ax.set_xlim(0, max(a + b for a, b in zip(ex_y, ex_mt)) * 1.16)
    ax.legend(frameon=False, fontsize=7.0, loc="lower right")
    ax.grid(axis="x", linestyle=":", alpha=0.4)

    fig.suptitle(
        "Study 53 — Full 27-Panel Cross-Panel Network Sweep (8,180 Profiles · 33.39M Pairs · 0 Cross-Panel Duplicates)",
        fontsize=10.5, fontweight="bold", y=0.99,
    )
    plt.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(FIG / "study53_network_sweep_27panel.png", dpi=220)
    fig.savefig(FIG / "study53_network_sweep_27panel.pdf")
    plt.close(fig)
    print("Wrote figures/study53_network_sweep_27panel.{png,pdf}")


if __name__ == "__main__":
    main()
