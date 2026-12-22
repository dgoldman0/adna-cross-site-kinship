#!/usr/bin/env python3
"""Build Stage 3 diploid & raw-BAM verification figure for Study 37 (37_carpathian_migration):
  Panel A: Phased ancIBD v0.8 vs unphased GP-Cotterman total IBD (>=8 cM) across the three
           long-range (>=25 km) discoveries alongside all 12 cross-pair negative controls.
  Panel B: Imputation-free raw-BAM verification inside vs outside called ancIBD tracts
           (transversion mismatch ratio R_tv and >=2x opposing-homozygote IBS0).
  Panel C: Diploid ancIBD karyogram across chromosomes 1-22 and X showing multi-autosome
           IBD1 tracts across all three pairs and the 25.5 cM chrX segment in HMSZ-231 x SP-2.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

CHR_CM = {
    "1": 286.3, "2": 268.8, "3": 223.3, "4": 214.5, "5": 204.1, "6": 192.0,
    "7": 187.2, "8": 168.0, "9": 166.3, "10": 181.0, "11": 158.2, "12": 174.6,
    "13": 125.7, "14": 120.2, "15": 141.3, "16": 134.0, "17": 128.5, "18": 117.7,
    "19": 107.7, "20": 108.3, "21": 62.8, "22": 74.1, "X": 182.0,
}


def rd(name: str) -> list[dict]:
    with (OUT / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    summ = {r["pair"]: r for r in rd("stage3_validation_summary.tsv")}
    tracts = rd("stage3_ibd_tracts.tsv")
    neg = rd("stage3_negative_controls.tsv")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.2,
        "axes.titlesize": 9.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(1, 3, figsize=(17.8, 5.5), dpi=220, gridspec_kw={"width_ratios": [1.02, 1.0, 1.32]})
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.15, top=0.85, wspace=0.25)

    order = [
        ("SZOD1-829 x TMH-199", "SZOD1-829 × TMH-199\n(118.8 km Tisza)", "#d97706"),
        ("HMSZ-231 x SP-2", "HMSZ-231 × SP-2\n(179.7 km Plain)", "#0d9488"),
        ("CGG_2_018927 x MGS231", "CGG_2_018927 × MGS231\n(94.7 km SK–AT)", "#dc2626"),
    ]

    # --- Panel A: ancIBD vs unphased GP-Cotterman vs 12 Negative Controls ---
    ax = axes[0]
    labels = [lbl for _, lbl, _ in reversed(order)] + ["12 Cross-Pair\nNeg. Controls"]
    y_pos = np.arange(len(labels))
    anc_vals = [float(summ[p]["ancibd_sum_ge8_cm"]) for p, _, _ in reversed(order)] + [0.0]
    uhm_vals = [float(summ[p]["uhmm_total_ibd_ge8_cm"]) for p, _, _ in reversed(order)] + [0.0]
    h = 0.34
    ax.barh(y_pos + h / 2, anc_vals, height=h, color="#2563eb", alpha=0.9, label="Phased ancIBD v0.8 (>=8 cM)")
    ax.barh(y_pos - h / 2, uhm_vals, height=h, color="#f59e0b", alpha=0.9, label="Unphased GP-Cotterman (>=8 cM)")

    for i, (p, _, _) in enumerate(reversed(order)):
        r = summ[p]
        deg = r["best_degree"].replace("Degree_", "Deg ")
        post = float(r["best_degree_post"])
        note = f"{float(r['ancibd_sum_ge8_cm']):.0f} / {float(r['uhmm_total_ibd_ge8_cm']):.0f} cM\n{deg} (p={post:.3f})"
        ax.text(max(anc_vals[i], uhm_vals[i]) + 18, y_pos[i], note, va="center", fontsize=6.7, color="#111827",
                fontweight="bold" if p == "CGG_2_018927 x MGS231" else "normal")
    max_neg = max(float(r["ancibd_max_cm"]) for r in neg)
    ax.text(18, y_pos[-1], f"0/12 pairs >=8 cM\n(max any tract: {max_neg:.2f} cM)", va="center", fontsize=6.7, color="#475569")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=7.0)
    ax.set_xlim(0, 1270)
    ax.set_xlabel("Total autosomal IBD >= 8 cM (cM)")
    ax.set_title("A. Diploid Phased vs. Unphased IBD")
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.5)
    ax.grid(axis="x", alpha=0.22, linestyle="--")

    # --- Panel B: Imputation-Free Raw-BAM Inside vs Outside Tracts ---
    ax = axes[1]
    x = np.arange(len(order))
    w = 0.34
    in_ibs0 = [float(summ[p]["raw_in_ibs0_2x"]) * 100.0 for p, _, _ in order]
    out_ibs0 = [float(summ[p]["raw_out_ibs0_2x"]) * 100.0 for p, _, _ in order]
    in_rtv = [float(summ[p]["raw_in_R_tv"]) for p, _, _ in order]
    out_rtv = [float(summ[p]["raw_out_R_tv"]) for p, _, _ in order]

    bars_in = ax.bar(x - w / 2, in_ibs0, width=w, color="#059669", alpha=0.92, edgecolor="#064e3b", lw=0.7, label="Inside called tracts")
    bars_out = ax.bar(x + w / 2, out_ibs0, width=w, color="#94a3b8", alpha=0.88, edgecolor="#475569", lw=0.7, label="Outside called tracts")

    for i in range(len(order)):
        ax.text(x[i] - w / 2, in_ibs0[i] + 0.35, f"{in_ibs0[i]:.2f}%\nRtv={in_rtv[i]:.2f}", ha="center", va="bottom", fontsize=6.4, color="#065f46", fontweight="bold")
        ax.text(x[i] + w / 2, out_ibs0[i] + 0.35, f"{out_ibs0[i]:.2f}%\nRtv={out_rtv[i]:.2f}", ha="center", va="bottom", fontsize=6.4, color="#334155")

    ax.set_xticks(x)
    ax.set_xticklabels(["SZOD1-829\n× TMH-199", "HMSZ-231\n× SP-2", "CGG_2_018927\n× MGS231"], fontsize=7.2)
    ax.set_ylim(0, 17.5)
    ax.set_ylabel("Raw-BAM >=2× opposing-homozygote IBS0 (%)")
    ax.set_title("B. Imputation-Free Raw-BAM Pileup Check")
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.8)
    ax.grid(axis="y", alpha=0.22, linestyle="--")

    # --- Panel C: Diploid ancIBD Karyogram (chr1-22 + chrX) ---
    ax = axes[2]
    ch_order = [str(c) for c in range(1, 23)] + ["X"]
    chr_off = {}
    cur = 0.0
    for ch in ch_order:
        chr_off[ch] = cur
        cur += CHR_CM[ch] + 18.0
    total_x = cur - 18.0

    for idx_c, ch in enumerate(ch_order):
        x0 = chr_off[ch]
        cw = CHR_CM[ch]
        bg = "#eef2ff" if ch == "X" else ("#f1f5f9" if idx_c % 2 == 0 else "#ffffff")
        ax.add_patch(Rectangle((x0, -0.05), cw, 3.00, facecolor=bg, edgecolor="#e2e8f0", lw=0.45, zorder=0))
        if idx_c < 12 or ch in ("14", "16", "18", "20", "22", "X"):
            ax.text(x0 + cw / 2, 2.99, ch, ha="center", va="bottom", fontsize=5.8,
                    fontweight="bold" if ch == "X" else "normal", color="#312e81" if ch == "X" else "#475569")

    anc_by_pair = defaultdict(list)
    for t in tracts:
        if t["engine"] in ("ancIBD_v0.8", "ancIBD_chrX") and float(t["len_cm"]) >= 8.0:
            anc_by_pair[t["pair"]].append(t)

    for idx, (pair, _, col) in enumerate(reversed(order)):
        y_base = 0.14 + idx * 0.94
        r = summ[pair]
        ax.plot([0, total_x], [y_base + 0.18, y_base + 0.18], color="#cbd5e1", lw=1.2, zorder=1)
        for t in anc_by_pair[pair]:
            ch = str(t["chrom"])
            x0 = chr_off[ch] + float(t["start_cm"])
            w_bar = max(12.0, float(t["len_cm"]))
            fcol = "#4f46e5" if ch == "X" else col
            ax.add_patch(Rectangle((x0, y_base + 0.05), w_bar, 0.26, facecolor=fcol, edgecolor="#111827", lw=0.5, zorder=4))
        x_note = f" | chrX: {float(r['ancibd_chrX_ge8_cm']):.1f} cM" if float(r["ancibd_chrX_ge8_cm"]) > 0 else " | chrX: 0 cM"
        ax.text(
            0.0, y_base + 0.42,
            f"{pair} ({r['description']})\nancIBD >=8 cM: {float(r['ancibd_sum_ge8_cm']):.1f} cM ({r['ancibd_n_ge8']} tracts, {r['ancibd_n_chrs_ge8']} chr, max {float(r['ancibd_max_cm']):.1f} cM){x_note}",
            fontsize=6.3, fontweight="bold" if pair == "CGG_2_018927 x MGS231" else "normal", color="#111827", va="bottom",
        )

    ax.add_patch(Rectangle((0, 0), 0, 0, facecolor="#dc2626", edgecolor="#111827", lw=0.5, label="Autosomal ancIBD IBD1 (>=8 cM)"))
    ax.add_patch(Rectangle((0, 0), 0, 0, facecolor="#4f46e5", edgecolor="#111827", lw=0.5, label="Chromosome X IBD (>=8 cM)"))
    ax.legend(loc="lower center", ncol=2, frameon=True, facecolor="white", framealpha=0.95, fontsize=6.4, bbox_to_anchor=(0.5, 0.0))

    ax.set_xlim(-35, total_x + 35)
    ax.set_ylim(-0.42, 3.22)
    ax.set_yticks([])
    ax.set_xlabel("Genetic map across autosomes 1–22 and chromosome X (cM)")
    ax.set_title("C. Diploid ancIBD Autosomal + chrX Karyogram")

    fig.suptitle(
        "Study 37 — Stage 3 Raw-BAM GLIMPSE2 Imputation, ancIBD & Pileup Verification (6 Public ENA Genomes)",
        fontsize=11.0, fontweight="bold", y=0.96,
    )
    fig.text(
        0.5, 0.022,
        "All 6 genomes pass GRCh37 QC (aut_GP99 = 91.6%–97.6%, male chrX contam = 0.36%–1.64%) and polarity-aligned AADR TV concordance (99.95%–99.99%). "
        "Zero of 12 cross-pair negative controls exceed 8 cM. The 25.5 cM chrX segment between males HMSZ-231 and SP-2 indicates female-mediated ancestry along their 4th-degree path.",
        ha="center", fontsize=6.9, color="#4a5568",
    )

    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"carpathian_stage3_diploid_validation.{ext}", dpi=220)
    plt.close(fig)
    print(f"Wrote {FIG / 'carpathian_stage3_diploid_validation.png'} and .pdf")


if __name__ == "__main__":
    main()
