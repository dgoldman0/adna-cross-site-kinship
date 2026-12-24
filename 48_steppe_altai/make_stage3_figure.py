#!/usr/bin/env python3
"""Build Study 48 Stage 3 raw-BAM diploid validation figure (PNG + PDF)."""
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


def load_tsv(p: Path) -> list[dict[str, str]]:
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    pairs = load_tsv(OUT / "stage3_pair_summary.tsv")
    tracts = load_tsv(OUT / "stage3_tract_audit.tsv")

    plt.rcParams.update({
        "font.size": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.5), dpi=220)

    # Panel A: Horizontal bar comparison of ancIBD >=4, >=8, >=12 cM across all 10 Study 48 pairs
    short_names = []
    v4, v8, v12, rtvs = [], [], [], []
    for r in pairs:
        a = r["id1"].replace(".AG", "").replace("_alt.SG", "").replace(".SG", "")
        b = r["id2"].replace(".AG", "").replace("_alt.SG", "").replace(".SG", "")
        tag = ""
        if r["pair_label"].startswith("focal_lead:sarmatian"):
            tag = " [160 km KZxRU]"
        elif r["pair_label"].startswith("focal_lead:yenisei"):
            tag = " [385 km Yenisei]"
        elif r["pair_label"].startswith("neg_ctrl:"):
            tag = " [Karasuk ctrl]"
        else:
            tag = " [cross-neg]"
        short_names.append(f"{a} x {b}{tag}")
        v4.append(float(r["sum_ge4_cm"]))
        v8.append(float(r["sum_ge8_cm"]))
        v12.append(float(r["sum_ge12_cm"]))
        rtvs.append(float(r["gw_raw_R_tv"]))

    y = np.arange(len(short_names))
    # Use symlog x-axis so both 1,683 cM (BSB002xMJ-56) and 112 cM / 13-29 cM are clearly legible!
    ax1.barh(y + 0.24, v4, height=0.24, color="#9ecae1", label=">=4 cM total")
    ax1.barh(y, v8, height=0.24, color="#3182bd", label=">=8 cM total")
    ax1.barh(y - 0.24, v12, height=0.24, color="#d95f02", label=">=12 cM total")
    ax1.set_yticks(y)
    ax1.set_yticklabels(short_names, fontsize=8.3)
    ax1.invert_yaxis()
    ax1.set_xscale("symlog", linthresh=30.0)
    ax1.set_xlim(0, 35000)
    for i in range(len(y)):
        lbl = f" {v4[i]:.0f}/{v8[i]:.0f}/{v12[i]:.0f} cM (R_tv={rtvs[i]:.3f})"
        ax1.text(max(v4[i], 0.5) * 1.06 + 1.2, y[i], lbl, va="center", fontsize=7.4)
    ax1.set_xlabel("Official ancIBD v0.8 total cM (>=220 SNPs/cM, symlog scale)")
    ax1.set_title("A. All 10 Study 48 Stage 3 Pairs (ancIBD & Raw-BAM R_tv)")
    ax1.legend(loc="lower right", fontsize=8.0, frameon=True, framealpha=0.92)

    # Panel B: Tract-level length vs raw-BAM R_tv depression (inside - outside) for BSB002xMJ-56 vs RISE497xRISE554
    sarm_t = [t for t in tracts if t["pair_label"] == "focal_lead:sarmatian_kz_ru_160km"]
    yen_t = [t for t in tracts if t["pair_label"] == "focal_lead:yenisei_385km_cisbaikal"]
    neg_t = [t for t in tracts if not t["pair_label"].startswith("focal_lead:")]

    def _pts(rows):
        xs, ys = [], []
        for t in rows:
            try:
                rin, rout = float(t["raw_in_R_tv"]), float(t["raw_out_R_tv"])
            except ValueError:
                continue
            if np.isfinite(rin) and np.isfinite(rout):
                xs.append(float(t["len_cm"]))
                ys.append(rin - rout)
        return xs, ys

    sx, sy = _pts(sarm_t)
    yx, yy = _pts(yen_t)
    nx, ny = _pts(neg_t)

    ax2.axhline(0.0, color="#555555", ls="--", lw=1.0)
    ax2.axvline(12.0, color="#b2182b", ls=":", lw=1.1, label="12 cM panel threshold")
    ax2.scatter(nx, ny, c="#bdbdbd", marker="x", s=40, label=f"Neg. controls >=4 cM (n={len(nx)})", zorder=2)
    ax2.scatter(yx, yy, c="#7570b3", marker="D", s=58, edgecolors="#222222", linewidths=0.6,
                label=f"RISE497 x RISE554 (n={len(yx)}, max 10.9 cM)", zorder=4)
    ax2.scatter(sx, sy, c="#d95f02", marker="o", s=54, edgecolors="#222222", linewidths=0.6,
                label=f"BSB002 x MJ-56 (n={len(sx)}, max 105.2 cM)", zorder=5)

    # Annotate key validated tracts
    for t in sarm_t[:3]:
        ax2.annotate(f"chr{t['chrom']} ({float(t['len_cm']):.0f} cM)",
                     (float(t["len_cm"]), float(t["raw_in_R_tv"]) - float(t["raw_out_R_tv"])),
                     xytext=(-38, -16 if t["chrom"] == "17" else 10), textcoords="offset points", fontsize=7.8)
    for t in yen_t[:2]:
        offs = (32, -22) if t["chrom"] == "11" else (30, -2)
        ax2.annotate(f"chr{t['chrom']} ({float(t['len_cm']):.1f} cM)",
                     (float(t["len_cm"]), float(t["raw_in_R_tv"]) - float(t["raw_out_R_tv"])),
                     xytext=offs, textcoords="offset points", fontsize=7.8, color="#4a3f8a",
                     arrowprops=dict(arrowstyle="-", color="#4a3f8a", lw=0.6))

    ax2.set_xlabel("ancIBD tract length (cM)")
    ax2.set_ylabel("Raw-BAM R_tv shift (inside - outside chromosome)")
    ax2.set_title("B. Tract Length Spectrum & Raw-BAM R_tv Support")
    ax2.set_xlim(0, 115)
    ax2.set_ylim(-0.62, 0.25)
    ax2.legend(loc="lower right", fontsize=7.8, frameon=True, framealpha=0.92)

    fig.suptitle("Study 48 Stage 3 Raw-BAM Diploid Validation: 160 km Sarmatian 2nd-Deg vs. 385 km Yenisei Founder IBD",
                 fontsize=11.0, fontweight="bold", y=0.98)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(FIG / "study48_stage3_bam_validation.png", dpi=220)
    fig.savefig(FIG / "study48_stage3_bam_validation.pdf")
    plt.close(fig)
    print("Saved Study 48 Stage 3 figure.")


if __name__ == "__main__":
    main()
