#!/usr/bin/env python3
"""Build publication-quality Phase 2 summary figure for Study 43 (43_late_antique_frontier_mtdna)."""
from __future__ import annotations

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG_DIR = HERE / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def main() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    ts = pd.read_csv(OUT / "phase2_target_summary.tsv", sep="\t")
    nc = pd.read_csv(OUT / "phase2_negative_control_calibration.tsv", sep="\t")
    w7 = pd.read_csv(OUT / "phase2_r11109_r10668_chr7_windows.tsv", sep="\t")

    # Order targets by cohort group and cm_per_jewish_pair_ge4
    order = [
        ("R3481", "Doclea ME 251 CE (-oAegean, #1 drift)", "Imperial Roman Med"),
        ("R11109", "Isola Sacra Rome 200 CE (J-Y15222)", "Imperial Roman Med"),
        ("R1557", "Urbino IT 125 CE (mt K1a1)", "Imperial Roman Med"),
        ("R11832", "Sardinia 297 CE (basal mt K2a2a)", "Imperial Roman Med"),
        ("R10668", "Ovilava AT 215 CE (-oLevant, J-Z39726)", "Frontier -oLevant"),
        ("R11563", "Pons Saravi FR 208 CE (-oLevant)", "Frontier -oLevant"),
        ("R1291", "Rome 950 CE (mt K1a)", "Early Medieval"),
        ("R9919", "Doclea ME 990 CE (mt U4a2)", "Early Medieval"),
    ]
    ts_idx = ts.set_index("master_id")
    rows = []
    for mid, lbl, grp in order:
        r = ts_idx.loc[mid]
        rows.append(dict(
            label=f"{mid}  {lbl}",
            group=grp,
            all_cm=float(r["cm_per_jewish_pair_ge4"]),
            erf_cm=float(r["erfurt_cm_per_pair"]),
            tar_cm=float(r["tarrega_cm_per_pair"]),
            nor_cm=float(r["norwich_cm_per_pair"]),
            n6=int(r["tracts_jewish_ge6"]),
            max_cm=float(r["max_jewish_cm"]),
        ))
    for _, r in nc.sort_values("cm_per_jewish_pair_ge4", ascending=False).iterrows():
        cid = str(r["control_id"]).replace(".SG", "")
        rows.append(dict(
            label=f"{cid}  Scandinavia IA (neg. ctrl)",
            group="Neg. Control (Scand. IA)",
            all_cm=float(r["cm_per_jewish_pair_ge4"]),
            erf_cm=float(r["erfurt_cm_per_pair"]),
            tar_cm=float(r["tarrega_cm_per_pair"]),
            nor_cm=float(r["norwich_cm_per_pair"]),
            n6=int(r["tracts_jewish_ge6"]),
            max_cm=float(r["max_jewish_cm"]),
        ))
    dfp = pd.DataFrame(rows)

    palette = {
        "Imperial Roman Med": "#1b6ca8",
        "Frontier -oLevant": "#d97706",
        "Early Medieval": "#64748b",
        "Neg. Control (Scand. IA)": "#94a3b8",
    }

    fig = plt.figure(figsize=(14.2, 6.2), dpi=220)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.12, 1.0], height_ratios=[1.0, 0.92],
                          left=0.22, right=0.975, top=0.89, bottom=0.11, wspace=0.24, hspace=0.30)

    # Panel A: Calibrated >=4 cM ancIBD sharing across all 8 targets vs 4 Scandinavian negative controls
    axA = fig.add_subplot(gs[:, 0])
    y = np.arange(len(dfp))[::-1]
    colors = [palette[g] for g in dfp["group"]]
    axA.barh(y, dfp["all_cm"], height=0.62, color=colors, alpha=0.82, edgecolor="#1e293b", linewidth=0.5, zorder=2)

    # Overlay Erfurt, Tarrega, and Norwich per-pair dots
    axA.scatter(dfp["tar_cm"], y + 0.14, s=26, color="#7c3aed", marker="D", label="Tàrrega (n=7)", zorder=4)
    axA.scatter(dfp["erf_cm"], y - 0.02, s=24, color="#0f172a", marker="o", label="Erfurt (n=25)", zorder=4)
    axA.scatter(dfp["nor_cm"], y - 0.16, s=30, color="#059669", marker="^", label="Norwich SG (n=2)", zorder=4)

    nc_mean = float(nc["cm_per_jewish_pair_ge4"].mean())
    axA.axvline(nc_mean, color="#475569", linestyle="--", linewidth=1.2, zorder=1)
    axA.axhline(3.5, color="#cbd5e1", linestyle=":", linewidth=1.1)
    axA.text(13.3, 3.58, f"Scand. neg-ctrl mean = {nc_mean:.2f} cM/pair  (dashed line)",
             fontsize=7.8, color="#334155", va="bottom", ha="right",
             bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.9, edgecolor="none"))

    for yi, (_, row) in zip(y, dfp.iterrows()):
        tag = f"({row['n6']} ≥6 cM; max {row['max_cm']:.1f})"
        x_txt = max(row["all_cm"], row["tar_cm"], row["erf_cm"]) + 0.30
        axA.text(x_txt, yi, tag, va="center", fontsize=7.6, color="#334155")

    axA.set_yticks(y)
    axA.set_yticklabels(dfp["label"], fontsize=8.3)
    axA.set_xlim(0, 13.6)
    axA.set_xlabel("Mean density-filtered ancIBD ≥ 4 cM per Jewish partner (cM / pair; ≥220 SNPs/cM)")
    axA.set_title("A. Cross-Panel Sharing vs. 34 Medieval Jews (0 / 272 pairs ≥ 8 cM)", loc="left", fontweight="bold", fontsize=10.2)
    axA.legend(loc="lower right", bbox_to_anchor=(0.99, 0.01), frameon=True, framealpha=0.95, fontsize=7.6, title="Community rate", title_fontsize=7.8)

    # Panel B1 (top right): chr7 raw-BAM x raw-BAM mismatch ratio for R11109 x R10668
    axB1 = fig.add_subplot(gs[0, 1])
    axB1.axvspan(114.11, 130.76, color="#fde68a", alpha=0.55, zorder=1, label="ancIBD 10.43 cM tract (114.1–130.8 Mb)")
    axB1.plot(w7["mid_mb"], w7["raw_R_all"], color="#1d4ed8", linewidth=1.4, marker="o", markersize=3.0, label="Raw BAM × BAM R_all (outside bg = 0.939)", zorder=3)
    axB1.plot(w7["mid_mb"], w7["raw_R_tv"], color="#dc2626", linewidth=1.15, linestyle="--", marker="s", markersize=2.6, label="Raw BAM × BAM R_tv (outside bg = 0.922)", zorder=3)
    axB1.axhline(0.939, color="#1d4ed8", linestyle=":", linewidth=0.9, alpha=0.7)
    axB1.axhline(0.704, color="#b45309", linestyle=":", linewidth=1.0, alpha=0.85)
    axB1.text(2, 0.54, "Expected IBD1 (0.75 × bg = 0.704)", fontsize=7.6, color="#92400e",
              bbox=dict(boxstyle="round,pad=0.18", facecolor="white", alpha=0.85, edgecolor="none"))
    axB1.set_xlim(0, 160)
    axB1.set_ylim(0.48, 1.38)
    axB1.set_ylabel("Raw-BAM mismatch ratio (R)")
    axB1.set_title("B. Trans-Alpine IBD: R11109 (Rome) × R10668 (Ovilava, 725 km)", loc="left", fontweight="bold", fontsize=9.6)
    axB1.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.2)
    axB1.text(122.4, 1.34, "10.43 cM | 5,354 SNPs\nR_tv = 0.705 vs 0.922", ha="center", va="top",
              fontsize=7.6, fontweight="bold", color="#78350f",
              bbox=dict(boxstyle="round,pad=0.25", facecolor="#fffbeb", edgecolor="#d97706", lw=0.8))

    # Panel B2 (bottom right): chr7 GP>=0.99 opposing-homozygote rate across chr7
    axB2 = fig.add_subplot(gs[1, 1], sharex=axB1)
    axB2.axvspan(114.11, 130.76, color="#fde68a", alpha=0.55, zorder=1)
    axB2.bar(w7["mid_mb"], w7["gp99_oh_rate"] * 100.0, width=3.4, color="#334155", alpha=0.82, zorder=2)
    axB2.axhline(9.11, color="#64748b", linestyle="--", linewidth=1.0, zorder=1)
    axB2.text(2.5, 20.1, "Outside bg OH = 9.11% (dashed)", fontsize=7.5, color="#334155", va="top",
              bbox=dict(boxstyle="round,pad=0.18", facecolor="white", alpha=0.92, edgecolor="#cbd5e1", lw=0.5))
    axB2.annotate("0 / 3,116 OH inside tract\n(LLR = +13.98 thinned; +846.3 all)",
                  xy=(122.4, 0.35), xytext=(86, 17.8),
                  arrowprops=dict(arrowstyle="->", color="#92400e", lw=1.2),
                  fontsize=7.6, fontweight="bold", color="#78350f",
                  bbox=dict(boxstyle="round,pad=0.25", facecolor="#fffbeb", edgecolor="#d97706", lw=0.8))
    axB2.set_ylim(0, 21.2)
    axB2.set_xlabel("Chromosome 7 physical position (Mb, GRCh37)")
    axB2.set_ylabel("GP≥0.99 opposing hom. (%)")

    fig.suptitle("Study 43 Phase 2: Diploid GLIMPSE2 + ancIBD Screen of 8 PRJEB53564 Mediterranean & Frontier Genomes",
                 fontsize=12.0, fontweight="bold", y=0.965)

    for ext in ("png", "pdf"):
        out_p = FIG_DIR / f"study43_phase2_diploid_ancibd.{ext}"
        fig.savefig(out_p, dpi=220)
        print("Wrote", out_p)


if __name__ == "__main__":
    main()
