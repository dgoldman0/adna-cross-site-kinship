#!/usr/bin/env python3
"""Build publication-grade 3-panel summary figure for Study 32 (32_roman_iberia):
  Panel A: Roman & Visigothic Iberia kinship screen (Z_all vs Z_tv across focal triggers,
           568.5 km cross-site control, unannotated cross-release/within-site leads,
           4-way distant extensions, and rejected 240 km cross-site background pairs).
  Panel B: Lucena (Cortijo Coracho Basilica) Eastern Mediterranean f4 benchmark and
           release-version sensitivity (narrow Levant vs Anatolia/Caucasus vs broad West Anatolia).
  Panel C: Carrión et al. 2026 published vs released autosomal SNP audit (n=243) and
           direct ENA BAM (ERR18053091) forensic audit on I36197.
"""
from __future__ import annotations

import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def rd(name: str) -> list[dict]:
    with (OUT / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.titlesize": 9.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": True,
        "legend.framealpha": 0.92,
        "legend.edgecolor": "#cccccc",
    })

    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.3), dpi=300, gridspec_kw={"width_ratios": [1.18, 1.0, 1.08]})
    fig.subplots_adjust(left=0.048, right=0.985, top=0.87, bottom=0.13, wspace=0.28)

    # ── PANEL A: Kinship Screen (Z_all vs Z_tv) ──────────────────────────────────
    ax = axes[0]
    ml = [r for r in rd("main_leads.tsv") if r["pair_role"] == "focal" and r["status"] == "scored"]
    dl = rd("distant_leads.tsv")
    rels = {tuple(sorted((r["a"], r["b"]))) for r in rd("relationships.tsv")}

    # Distant leads
    d_pos_x, d_pos_y = [], []
    d_xsite_x, d_xsite_y = [], []
    for r in dl:
        zv, ztv = float(r["z"]), float(r["z_tv"])
        if r["xsite_nom"] == "1":
            d_xsite_x.append(zv); d_xsite_y.append(ztv)
        elif float(r["common_4way_longest_cm"]) >= 12.0 or (float(r["gk_all_llr"]) >= 15.0 and float(r["gk_tv_llr"]) >= 8.0):
            d_pos_x.append(zv); d_pos_y.append(ztv)

    rec_x, rec_y = [], []
    unrec_x, unrec_y = [], []
    xsite_ctrl = None
    for r in ml:
        if r["trigger"] != "1":
            continue
        zv, ztv = float(r["z"]), float(r["z_tv"])
        if r["geography"] == "cross_site":
            xsite_ctrl = (zv, ztv, r)
        elif r["recorded"] != "-":
            rec_x.append(zv); rec_y.append(ztv)
        else:
            unrec_x.append(zv); unrec_y.append(ztv)

    ax.axvline(4.43, color="#888888", ls="--", lw=0.9, zorder=1)
    ax.axhline(2.0, color="#888888", ls="--", lw=0.9, zorder=1)
    ax.axvspan(0, 4.43, color="#f4f4f4", alpha=0.55, zorder=0)

    ax.scatter(d_pos_x, d_pos_y, s=30, marker="s", color="#1b9e77", edgecolor="white", lw=0.4, alpha=0.88, zorder=3, label="4-way distant IBD (n=34)")
    ax.scatter(d_xsite_x, d_xsite_y, s=46, marker="^", facecolor="#f0f0f0", edgecolor="#555555", lw=1.0, zorder=4, label="Cross-site 240 km, 0 cM (n=2)")
    ax.scatter(rec_x, rec_y, s=36, marker="o", color="#2b5c8f", edgecolor="white", lw=0.4, alpha=0.88, zorder=4, label="Published within-site triggers (n=41)")
    ax.scatter(unrec_x, unrec_y, s=54, marker="D", color="#d95f02", edgecolor="black", lw=0.55, zorder=5, label="Unannotated triggers (n=3)")
    if xsite_ctrl:
        ax.scatter([xsite_ctrl[0]], [xsite_ctrl[1]], s=150, marker="*", color="#e6ab02", edgecolor="black", lw=0.7, zorder=6, label="568.5 km control I22103×I23273")

    # Crisp non-overlapping callouts
    ax.annotate(
        "I22103 × I23273 (568.5 km)\nCastelló × Mérida · 20/20 votes",
        xy=(xsite_ctrl[0], xsite_ctrl[1]), xytext=(16.5, 5.2),
        fontsize=7.3, fontweight="bold", color="#5a4100",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fff8dc", ec="#c29b00", lw=0.7),
        arrowprops=dict(arrowstyle="->", color="#8a6d00", lw=0.8, connectionstyle="arc3,rad=0.12"),
    )
    ax.annotate(
        "I3576 × I3583 (El Castillón)\n& ldo040 × ldo257 (Las Gobas)",
        xy=(8.93, 5.99), xytext=(9.5, 22.0),
        fontsize=7.1, color="#8c3b00",
        bbox=dict(boxstyle="round,pad=0.22", fc="#fff5ee", ec="#d95f02", lw=0.6),
        arrowprops=dict(arrowstyle="->", color="#d95f02", lw=0.75, connectionstyle="arc3,rad=0.10"),
    )
    ax.annotate(
        "I37212 → Coracho Fam A\n& R10506/07 → Miroiço",
        xy=(4.58, 4.74), xytext=(12.0, 0.9),
        fontsize=7.0, color="#0d5e46",
        bbox=dict(boxstyle="round,pad=0.22", fc="#eefaf6", ec="#1b9e77", lw=0.6),
        arrowprops=dict(arrowstyle="->", color="#1b9e77", lw=0.75, connectionstyle="arc3,rad=-0.08"),
    )
    ax.annotate(
        "I18198/I18399 × I36197\n(Almería × Lucena, rejected)",
        xy=(3.77, 2.35), xytext=(1.3, 15.2),
        fontsize=6.8, color="#444444",
        bbox=dict(boxstyle="round,pad=0.20", fc="#f8f8f8", ec="#888888", lw=0.5),
        arrowprops=dict(arrowstyle="->", color="#666666", lw=0.7, connectionstyle="arc3,rad=0.06"),
    )

    ax.set_xlim(0.2, 40.0)
    ax.set_ylim(-0.8, 35.5)
    ax.set_xlabel("All-marker adaptive kinship Z-score")
    ax.set_ylabel("Transversion adaptive kinship Z-score")
    ax.set_title("A. Roman & Visigothic Iberia Kinship Screen (n = 296)")
    ax.legend(loc="upper left", fontsize=7.0, handletextpad=0.3, borderpad=0.35)
    ax.grid(True, ls=":", alpha=0.35)

    # ── PANEL B: Lucena f4 Benchmark & Version Sensitivity ───────────────────────
    ax = axes[1]
    ver = rd("lucena_f4_version_sensitivity.tsv")
    labels = [
        "All 13 pruned\nLucena burials",
        "Omit 3 expanded\n(≥2× release, n=10)",
        "Exact match\npub = rel (n=4)",
        "Omit Fam A rep\nI35949 (n=12)",
    ]
    y_pos = np.arange(len(ver))[::-1]

    ax.axvspan(-1.96, 1.96, color="#e8eef5", alpha=0.75, zorder=0, label="|Z| < 1.96 null band")
    ax.axvline(0.0, color="#555555", lw=0.9, ls="-", zorder=1)
    ax.axvline(-1.96, color="#9aaec6", lw=0.7, ls=":", zorder=1)
    ax.axvline(1.96, color="#9aaec6", lw=0.7, ls=":", zorder=1)

    off = 0.14
    for yi, r in zip(y_pos, ver):
        nz_a, nz_t = float(r["narrow_z_all"]), float(r["narrow_z_tv"])
        bz_a, bz_t = float(r["broad_z_all"]), float(r["broad_z_tv"])
        # Narrow contrast (Levant vs Anatolia/Caucasus Imperial Italy)
        ax.scatter([nz_a], [yi + off], s=58, marker="o", color="#2b5c8f", edgecolor="white", lw=0.5, zorder=4)
        ax.scatter([nz_t], [yi - off], s=50, marker="s", facecolor="white", edgecolor="#2b5c8f", lw=1.2, zorder=4)
        # Broad contrast (West Anatolia vs Iberia IA)
        ax.scatter([bz_a], [yi + off], s=58, marker="o", color="#c0392b", edgecolor="white", lw=0.5, zorder=4)
        ax.scatter([bz_t], [yi - off], s=50, marker="s", facecolor="white", edgecolor="#c0392b", lw=1.2, zorder=4)
        # Compact value labels
        ax.text(bz_a + 0.30, yi + off, f"+{bz_a:.1f}", va="center", ha="left", fontsize=7.0, color="#8f2419")
        ax.text(bz_t + 0.30, yi - off, f"+{bz_t:.1f}", va="center", ha="left", fontsize=6.9, color="#8f2419")
        ax.text(nz_a + 0.30, yi + off, f"{nz_a:+.1f}", va="center", ha="left", fontsize=6.8, color="#1d3f63")
        ax.text(nz_t - 0.30, yi - off, f"{nz_t:+.1f}", va="center", ha="right", fontsize=6.8, color="#1d3f63")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=7.8)
    ax.set_xlim(-3.4, 11.4)
    ax.set_ylim(-1.05, 3.60)
    ax.set_xlabel("5 cM block-jackknife f4 Z-score")
    ax.set_title("B. Lucena Eastern Med f4 & Version Sensitivity")
    leg_b = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#2b5c8f", markersize=6.5, label="Narrow Levant vs Anat (All)"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor="white", markeredgecolor="#2b5c8f", markeredgewidth=1.2, markersize=6.0, label="Narrow Levant vs Anat (TV)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#c0392b", markersize=6.5, label="Broad W. Anatolia vs IA (All)"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor="white", markeredgecolor="#c0392b", markeredgewidth=1.2, markersize=6.0, label="Broad W. Anatolia vs IA (TV)"),
    ]
    ax.legend(handles=leg_b, loc="lower right", fontsize=6.6, ncol=2, columnspacing=0.8, borderpad=0.32, handletextpad=0.25)
    ax.grid(True, axis="x", ls=":", alpha=0.35)

    # ── PANEL C: Carrión Published vs Released SNPs & I36197 BAM Audit ──────────
    ax = axes[2]
    ca = rd("carrion_coverage_audit.tsv")
    pub_norm, rel_norm = [], []
    pub_exp, rel_exp = [], []
    exp_labels = {}
    for r in ca:
        if r["published_1240k_snps"] == "NA":
            continue
        p = int(r["published_1240k_snps"]) / 1e3
        q = int(r["released_autosomal_snps"]) / 1e3
        if r["expanded_ge_1p5x"] == "1":
            pub_exp.append(p); rel_exp.append(q)
            exp_labels[r["master_id"]] = (p, q, float(r["ratio_rel_to_pub"]))
        else:
            pub_norm.append(p); rel_norm.append(q)

    ax.plot([0, 1180], [0, 1180], color="#888888", ls="--", lw=0.9, zorder=1, label="1:1 (published = released)")
    ax.plot([0, 780], [0, 1170], color="#c0392b", ls=":", lw=0.8, alpha=0.7, zorder=1, label="1.5× expansion threshold")
    ax.scatter(pub_norm, rel_norm, s=20, color="#6d89a8", alpha=0.65, edgecolor="none", zorder=2, label=f"Concordant (<1.5×, n={len(pub_norm)})")
    ax.scatter(pub_exp, rel_exp, s=44, color="#d95f02", edgecolor="black", lw=0.5, zorder=4, label=f"Expanded ≥1.5× (n={len(pub_exp)}/243)")

    # Label top expanded libraries cleanly with white halos so text never clashes with diagonals
    callout_cfg = {
        "I36197": (107, 423, (175, 420), "I36197 (4.0× · BAM audited)"),
        "I37212": (295, 849, (430, 915), "I37212 (2.9× · Lucena)"),
        "I37213": (176, 592, (285, 585), "I37213 (3.4× · Lucena)"),
        "I23280": (132, 617, (170, 770), "I23280 (4.7× · Mérida)"),
        "I23283": (14, 111, (220, 128), "I23283 (7.7× · Mérida)"),
    }
    for mid, (_px, _py, xy_txt, label_txt) in callout_cfg.items():
        if mid in exp_labels:
            px, py, _ = exp_labels[mid]
            ax.annotate(
                label_txt, xy=(px, py), xytext=xy_txt,
                fontsize=6.9, fontweight="bold" if mid == "I36197" else "normal",
                color="#7a2c00" if mid == "I36197" else "#333333",
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.88),
                arrowprops=dict(arrowstyle="->", color="#a84300", lw=0.7),
                zorder=5,
            )

    # Forensic I36197 BAM audit callout box in lower-right open space
    bam = {r["metric"]: int(r["value"]) for r in rd("i36197_bam_audit.tsv")}
    pct = 100.0 * bam["hq_tv_agree_with_release"] / bam["hq_tv_single_allele_obs"]
    box_txt = (
        "ENA BAM Audit: I36197 (ERR18053091)\n"
        f"• Released .geno calls:  {bam['released_called_autosomal']:,}\n"
        f"• BAM aligned sites:     {bam['bam_any_aligned_base']:,}\n"
        f"• 0-depth in ENA BAM:  {bam['released_with_zero_bam_depth']:,}\n"
        f"• HQ TV match: {bam['hq_tv_agree_with_release']:,}/{bam['hq_tv_single_allele_obs']:,} ({pct:.2f}%)"
    )
    ax.text(
        0.97, 0.04, box_txt, transform=ax.transAxes,
        ha="right", va="bottom", fontsize=6.9, family="monospace",
        bbox=dict(boxstyle="round,pad=0.35", fc="#fffdf5", ec="#b58900", lw=0.8),
        zorder=6,
    )

    ax.set_xlim(-25, 1180)
    ax.set_ylim(-25, 1180)
    ax.set_xlabel("Published Table S1A autosomal 1240k SNPs (×10³)")
    ax.set_ylabel("Released .geno autosomal 1240k SNPs (×10³)")
    ax.set_title("C. Carrión 2026 Release Audit & I36197 BAM Check")
    ax.legend(loc="upper left", fontsize=6.8, borderpad=0.35, handletextpad=0.3)
    ax.grid(True, ls=":", alpha=0.35)

    fig.suptitle(
        "Study 32: Roman & Visigothic Iberia Cross-Site Kinship, Lucena Eastern Mediterranean f4, and Release-Integrity Audit",
        fontsize=11.0, fontweight="bold", y=0.96,
    )

    png_path = FIG / "roman_iberia_summary.png"
    pdf_path = FIG / "roman_iberia_summary.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    print(f"Wrote {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
