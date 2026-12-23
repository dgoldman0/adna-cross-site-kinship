#!/usr/bin/env python3
"""Build Stage 3 diploid & raw-BAM verification figure for Study 42 (42_iron_age_nw_europe):
  Panel A: Phased ancIBD v0.8 vs unphased GP-Cotterman total IBD (>=8 cM) across the two
           tested Scandinavian cross-site leads alongside all 4 cross-pair negative controls.
  Panel B: Imputation-free raw-BAM verification inside vs outside called ancIBD tracts
           (transversion mismatch ratio R_tv and >=2x opposing-homozygote IBS0).
  Panel C: Diploid ancIBD karyogram across chromosomes 1-22 and X showing multi-autosome
           IBD1 tracts in both pairs and the 32.35 cM male-female chrX tract in Pair 3.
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

    fig, axes = plt.subplots(1, 3, figsize=(18.2, 5.2), dpi=220, gridspec_kw={"width_ratios": [1.06, 0.94, 1.34]})
    fig.subplots_adjust(left=0.145, right=0.985, bottom=0.17, top=0.84, wspace=0.25)

    order = [
        ("CGG_2_106718 x CGG_2_107501", "CGG_2_106718 × CGG_2_107501\n(22.1 km Zealand DK)", "#0d9488"),
        ("CGG_2_105934 x CGG_2_106749", "CGG_2_105934 × CGG_2_106749\n(127.9 km Skåne–Bornholm)", "#dc2626"),
    ]

    # --- Panel A: ancIBD vs unphased GP-Cotterman vs 4 Negative Controls ---
    ax = axes[0]
    labels = [lbl for _, lbl, _ in reversed(order)] + ["4 Cross-Pair\nNeg. Controls"]
    y_pos = np.arange(len(labels))
    anc_vals = [float(summ[p]["ancibd_sum_ge8_cm"]) for p, _, _ in reversed(order)] + [
        max(float(r["ancibd_sum_ge8_cm"]) for r in neg)
    ]
    uhm_vals = [float(summ[p]["uhmm_total_ibd_ge8_cm"]) for p, _, _ in reversed(order)] + [0.0]
    h = 0.34
    ax.barh(y_pos + h / 2, anc_vals, height=h, color="#2563eb", alpha=0.9, label="Phased ancIBD v0.8 (>=8 cM)")
    ax.barh(y_pos[:-1] - h / 2, uhm_vals[:-1], height=h, color="#f59e0b", alpha=0.9, label="Unphased GP-Cotterman (>=8 cM)")

    for i, (p, _, _) in enumerate(reversed(order)):
        r = summ[p]
        deg = r["best_degree"].replace("Degree_", "Deg ")
        post = float(r["best_degree_post"])
        note = (
            f"ancIBD: {float(r['ancibd_sum_ge8_cm']):.1f} cM ({float(r['ancibd_sum_ge12_cm']):.1f} >=12)\n"
            f"uHMM: {float(r['uhmm_total_ibd_ge8_cm']):.1f} cM | {deg} (p={post:.2f})"
        )
        ax.text(max(anc_vals[i], uhm_vals[i]) + 8, y_pos[i], note, va="center", fontsize=6.6, color="#111827",
                fontweight="bold" if p == "CGG_2_105934 x CGG_2_106749" else "normal")
    max_neg = max(float(r["ancibd_max_cm"]) for r in neg)
    ax.text(max_neg + 10, y_pos[-1], f"0/4 pairs >=12 cM\n(max any tract: {max_neg:.2f} cM)", va="center", fontsize=6.6, color="#475569")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=6.9)
    ax.set_xlim(0, 425)
    ax.set_xlabel("Total autosomal IBD >= 8 cM (cM)")
    ax.set_title("A. Diploid Phased vs. Unphased IBD")
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=6.5)
    ax.grid(axis="x", alpha=0.22, linestyle="--")

    # --- Panel B: Imputation-Free Raw-BAM Inside vs Outside Tracts ---
    ax = axes[1]
    x = np.arange(len(order))
    w = 0.34
    in_ibs0 = [float(summ[p]["raw_in_ibs0_2x"]) * 100.0 for p, _, _ in order]
    out_ibs0 = [float(summ[p]["raw_out_ibs0_2x"]) * 100.0 for p, _, _ in order]
    in_rtv = [float(summ[p]["raw_in_R_tv"]) for p, _, _ in order]
    out_rtv = [float(summ[p]["raw_out_R_tv"]) for p, _, _ in order]

    ax.bar(x - w / 2, in_ibs0, width=w, color="#059669", alpha=0.92, edgecolor="#064e3b", lw=0.7, label="Inside called tracts")
    ax.bar(x + w / 2, out_ibs0, width=w, color="#94a3b8", alpha=0.88, edgecolor="#475569", lw=0.7, label="Outside called tracts")

    for i in range(len(order)):
        ax.text(x[i] - w / 2, in_ibs0[i] + 0.35, f"{in_ibs0[i]:.2f}%\nRtv={in_rtv[i]:.2f}", ha="center", va="bottom", fontsize=6.8, color="#065f46", fontweight="bold")
        ax.text(x[i] + w / 2, out_ibs0[i] + 0.35, f"{out_ibs0[i]:.2f}%\nRtv={out_rtv[i]:.2f}", ha="center", va="bottom", fontsize=6.8, color="#334155")

    ax.set_xticks(x)
    ax.set_xticklabels(["CGG_2_106718 × CGG_2_107501\n(22.1 km Zealand)", "CGG_2_105934 × CGG_2_106749\n(127.9 km SE–DK)"], fontsize=7.0)
    ax.set_ylim(0, 19.0)
    ax.set_ylabel("Raw-BAM >=2× opposing-homozygote IBS0 (%)")
    ax.set_title("B. Imputation-Free Raw-BAM Pileup Check")
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, fontsize=6.8)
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
        ax.add_patch(Rectangle((x0, -0.08), cw, 2.22, facecolor=bg, edgecolor="#e2e8f0", lw=0.45, zorder=0))
        if idx_c < 12 or ch in ("14", "16", "18", "20", "22", "X"):
            ax.text(x0 + cw / 2, 2.17, ch, ha="center", va="bottom", fontsize=5.8,
                    fontweight="bold" if ch == "X" else "normal", color="#312e81" if ch == "X" else "#475569")

    anc_by_pair = defaultdict(list)
    for t in tracts:
        if t["engine"] in ("ancIBD_v0.8", "ancIBD_chrX") and float(t["len_cm"]) >= 8.0:
            anc_by_pair[t["pair"]].append(t)

    for idx, (pair, _, col) in enumerate(reversed(order)):
        y_base = 0.16 + idx * 1.02
        r = summ[pair]
        ax.plot([0, total_x], [y_base + 0.18, y_base + 0.18], color="#cbd5e1", lw=1.2, zorder=1)
        for t in anc_by_pair[pair]:
            ch = str(t["chrom"])
            x0 = chr_off[ch] + float(t["start_cm"])
            w_bar = max(14.0, float(t["len_cm"]))
            fcol = "#4f46e5" if ch == "X" else col
            ax.add_patch(Rectangle((x0, y_base + 0.05), w_bar, 0.26, facecolor=fcol, edgecolor="#111827", lw=0.5, zorder=4))
        x_val = float(r["ancibd_chrX_ge8_cm"])
        x_note = f" | chrX: {x_val:.2f} cM" if x_val > 0 else " | chrX: 0 cM (>=8)"
        ax.text(
            0.0, y_base + 0.42,
            f"{pair} ({r['description']})\nancIBD >=8 cM: {float(r['ancibd_sum_ge8_cm']):.1f} cM ({r['ancibd_n_ge8']} tracts, {r['ancibd_n_chrs_ge8']} chr, max {float(r['ancibd_max_cm']):.1f} cM){x_note}",
            fontsize=6.4, fontweight="bold" if pair == "CGG_2_105934 x CGG_2_106749" else "normal", color="#111827", va="bottom",
        )

    ax.add_patch(Rectangle((0, 0), 0, 0, facecolor="#dc2626", edgecolor="#111827", lw=0.5, label="Autosomal ancIBD IBD1 (>=8 cM)"))
    ax.add_patch(Rectangle((0, 0), 0, 0, facecolor="#4f46e5", edgecolor="#111827", lw=0.5, label="Chromosome X IBD (>=8 cM)"))
    ax.legend(loc="lower center", ncol=2, frameon=True, facecolor="white", framealpha=0.95, fontsize=6.4, bbox_to_anchor=(0.5, 0.0))

    ax.set_xlim(-35, total_x + 35)
    ax.set_ylim(-0.38, 2.38)
    ax.set_yticks([])
    ax.set_xlabel("Genetic map across autosomes 1–22 and chromosome X (cM)")
    ax.set_title("C. Diploid ancIBD Autosomal + chrX Karyogram")

    fig.suptitle(
        "Study 42 — Stage 3 Raw-BAM GLIMPSE2 Imputation, ancIBD & Pileup Verification (4 Public PRJEB87274 Genomes)",
        fontsize=11.0, fontweight="bold", y=0.96,
    )
    fig.text(
        0.5, 0.025,
        "All 4 genomes pass GRCh37 QC (aut_GP99 = 95.1%–98.6%, male chrX contam = 0.45%–0.50%) and AADR GP>=0.99 TV concordance (99.97%–99.99%). "
        "0 of 4 southern-Scandinavian cross-pair controls reach 12 cM (max 8.39 cM). The 32.35 cM male–female chrX tract in Pair 3 weighs against an all-male path.",
        ha="center", fontsize=6.9, color="#4a5568",
    )

    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"iron_age_nw_europe_stage3_diploid_validation.{ext}", dpi=220)
    plt.close(fig)
    print(f"Wrote {FIG / 'iron_age_nw_europe_stage3_diploid_validation.png'} and .pdf")


if __name__ == "__main__":
    main()
