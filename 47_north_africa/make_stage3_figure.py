#!/usr/bin/env python3
"""Build Study 47 Stage 3 raw-BAM diploid validation figure (PNG + PDF)."""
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
    qc = load_tsv(OUT / "stage3_qc_and_roh.tsv")

    plt.rcParams.update({
        "font.size": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.6), dpi=220)

    # Panel A: ancIBD >= 8 cM vs raw-BAM 2x IBS0
    style = {
        "pos_ctrl": ("#1b9e77", "^", 78, "Kulubnarti archive pos. controls (3/3)", 5),
        "lead_kul": ("#d95f02", "o", 82, "Kulubnarti Stage 3 leads (3/3)", 6),
        "lead_can": ("#7570b3", "D", 85, "Gran Canaria lead (gun005 x gun008)", 6),
        "lead_taf": ("#e7298a", "s", 80, "Taforalt Pleistocene (TAF012 x TAF014)", 6),
        "neg_taf": ("#f781bf", "s", 54, "Taforalt same-cave controls (2)", 4),
        "neg_can": ("#9e9ac8", "D", 54, "Canaries inter-island controls (2)", 4),
        "bg_kul": ("#bdbdbd", "o", 36, "Kulubnarti 21-S-46 background (22)", 3),
        "cross": ("#d9d9d9", ".", 26, "Cross-region negative pairs (57)", 2),
    }
    buckets: dict[str, list[dict[str, str]]] = {k: [] for k in style}
    for r in pairs:
        lbl = r["pair_label"]
        if lbl.startswith("pos_ctrl:"):
            buckets["pos_ctrl"].append(r)
        elif lbl.startswith("focal_lead:kulubnarti"):
            buckets["lead_kul"].append(r)
        elif lbl.startswith("focal_lead:canaries"):
            buckets["lead_can"].append(r)
        elif lbl.startswith("focal_lead:taforalt"):
            buckets["lead_taf"].append(r)
        elif lbl.startswith("neg_ctrl:taforalt"):
            buckets["neg_taf"].append(r)
        elif lbl.startswith("neg_ctrl:canaries"):
            buckets["neg_can"].append(r)
        elif lbl.startswith("within:1C_kulubnarti"):
            buckets["bg_kul"].append(r)
        else:
            buckets["cross"].append(r)

    for k, (col, mk, sz, label, zord) in style.items():
        rows = buckets[k]
        if not rows:
            continue
        xs = [float(r["gw_raw_2x_ibs0"]) for r in rows]
        ys = [float(r["sum_ge8_cm"]) for r in rows]
        edge = "#222222" if zord >= 5 else "none"
        ax1.scatter(xs, ys, c=col, marker=mk, s=sz, label=label, zorder=zord,
                    edgecolors=edge, linewidths=0.7, alpha=0.92 if zord >= 4 else 0.72)

    # Highlight Kulubnarti background ceiling
    bg_max_y = max(float(r["sum_ge8_cm"]) for r in buckets["bg_kul"])
    ax1.axhline(bg_max_y, color="#737373", ls="--", lw=1.0, zorder=1)
    ax1.text(0.209, bg_max_y + 22, f"21-S-46 bg max ({bg_max_y:.0f} cM)", fontsize=7.8, color="#555555", ha="right")

    ann = {
        ("I18509.AG", "I6324.AG"): ("I18509xI6324\n(1.0d ctrl)", (8, -4)),
        ("I18525.AG", "I6336.AG"): ("I18525xI6336\n(2.5d ctrl)", (8, -6)),
        ("I18507.AG", "I18522.AG"): ("I18507xI18522 (2.5d ctrl)", (-108, 14)),
        ("I6324.AG", "I6336.AG"): ("I6324xI6336\n(390 cM)", (10, 14)),
        ("I18521.AG", "I18522.AG"): ("I18521xI18522\n(292 cM)", (-92, -10)),
        ("I18518.AG", "I6336.AG"): ("I18518xI6336\n(254 cM)", (18, 12)),
        ("gun005.SG", "gun008.SG"): ("gun005xgun008\n(169 cM >=8; 380 >=4)", (-26, -34)),
        ("TAF012.AG", "TAF014.AG"): ("TAF012xTAF014\n(564 cM)", (7, 8)),
        ("TAF009.AG", "TAF012.AG"): ("TAF009xTAF012\n(499 cM ctrl)", (7, -18)),
    }
    for r in pairs:
        k = (r["id1"], r["id2"])
        if k in ann:
            txt, (dx, dy) = ann[k]
            ax1.annotate(
                txt, (float(r["gw_raw_2x_ibs0"]), float(r["sum_ge8_cm"])),
                xytext=(dx, dy), textcoords="offset points", fontsize=7.8,
                arrowprops=dict(arrowstyle="-", color="#666666", lw=0.6),
            )

    ax1.set_xlabel("Imputation-free raw-BAM >=2x opposite-homozygote rate (IBS0)")
    ax1.set_ylabel("Official ancIBD v0.8 total >=8 cM (>=220 SNPs/cM)")
    ax1.set_title("A. Study 47 Stage 3: Diploid ancIBD vs. Raw-BAM IBS0 (91 pairs)")
    ax1.set_xlim(0.075, 0.212)
    ax1.set_ylim(-60, 1730)
    ax1.legend(loc="upper right", fontsize=7.6, frameon=True, framealpha=0.92)

    # Panel B: Individual GP-ROH (>=4 cM) vs raw-BAM >=2x TV heterozygosity
    g_colors = {
        "1A_canaries": ("#7570b3", "D", "Canary Islands (Gran Canaria / Tenerife)"),
        "1C_kulubnarti": ("#d95f02", "o", "Kulubnarti 21-S-46 (Christian Nubia)"),
        "1D_taforalt": ("#e7298a", "s", "Taforalt Cave (Pleistocene Morocco)"),
    }
    for grp, (col, mk, label) in g_colors.items():
        sub = [r for r in qc if r["group"] == grp]
        xs = [float(r["raw_bam_dp2_tv_het_rate"]) for r in sub]
        ys = [float(r["roh_sum_ge4_cm"]) for r in sub]
        ax2.scatter(xs, ys, c=col, marker=mk, s=78, label=label, edgecolors="#222222", linewidths=0.7, zorder=4)
        for r in sub:
            x, y = float(r["raw_bam_dp2_tv_het_rate"]), float(r["roh_sum_ge4_cm"])
            sid = r["sample_id"]
            offs = {
                "TAF012": (6, -4), "TAF014": (6, 4), "TAF009": (6, 6),
                "gun005": (-44, 6), "gun008": (6, 4), "gun011": (-40, 8),
                "I18507": (-42, 4), "I18522": (6, 4), "I6336": (6, -10),
                "I18525": (-44, -8), "I6324": (6, 4), "I18509": (6, -4),
                "I18521": (6, 4), "I18518": (-44, 6),
            }.get(sid, (6, 4))
            ax2.annotate(sid, (x, y), xytext=offs, textcoords="offset points", fontsize=7.8)

    ax2.set_xlabel("Imputation-free raw-BAM >=2x TV heterozygosity rate")
    ax2.set_ylabel("Individual diploid GP-ROH >=4 cM (cM)")
    ax2.set_title("B. Inbreeding & Bottleneck Context (14 genomes)")
    ax2.set_xlim(0.068, 0.168)
    ax2.set_ylim(-12, 225)
    ax2.legend(loc="upper left", fontsize=8.0, frameon=True, framealpha=0.92)

    fig.suptitle("Study 47 Stage 3 Raw-BAM Diploid Validation (GLIMPSE2 + ancIBD v0.8 + Raw-BAM Pileups)",
                 fontsize=11.5, fontweight="bold", y=0.98)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(FIG / "study47_stage3_bam_validation.png", dpi=220)
    fig.savefig(FIG / "study47_stage3_bam_validation.pdf")
    plt.close(fig)
    print("Saved Study 47 Stage 3 figure.")


if __name__ == "__main__":
    main()
