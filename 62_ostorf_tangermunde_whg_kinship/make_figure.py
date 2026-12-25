#!/usr/bin/env python3
"""Build 4-panel summary figure for Study 62 (Ostorf-Tangermunde WHG Late Neolithic Kinship)."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

HERE = Path(__file__).resolve().parent
MOD_A = HERE / "outputs" / "module_a"
MOD_B = HERE / "outputs" / "module_b"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

CHR_LEN_CM = {
    1: 286, 2: 268, 3: 223, 4: 214, 5: 204, 6: 192, 7: 187, 8: 168, 9: 166, 10: 181,
    11: 158, 12: 175, 13: 126, 14: 120, 15: 141, 16: 134, 17: 128, 18: 118, 19: 108,
    20: 108, 21: 63, 22: 74,
}


def read_tsv(p: Path) -> list[dict[str, str]]:
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> int:
    plt.rcParams.update({
        "font.sans-serif": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig = plt.figure(figsize=(16.5, 11.4), dpi=220)
    gs = fig.add_gridspec(2, 2, hspace=0.35, wspace=0.25, left=0.175, right=0.975, top=0.91, bottom=0.07)

    # --- Panel A: Diploid ancIBD (>= 8 cM and >= 12 cM) vs WHG Negative Controls ---
    ax_a = fig.add_subplot(gs[0, 0])
    ps = read_tsv(MOD_B / "stage3_pair_summary.tsv")
    order = [
        ("OST002 x OST003", "OST002 × OST003 (Ostorf, 4th deg)"),
        ("OST003 x TGM009", "OST003 × TGM009 (125 km, 5th–6th)"),
        ("OST002 x TGM009", "OST002 × TGM009 (125 km, 5th–6th)"),
        ("OST001 x OST003", "OST001 × OST003 (low-cov GP99 27%*)"),
        ("OST001 x OST002", "OST001 × OST002 (low-cov GP99 27%*)"),
        ("OST001 x TGM009", "OST001 × TGM009 (low-cov GP99 27%*)"),
        ("I1565 x OST001", "I1565 × OST001 (ctrl, low-cov*)"),
        ("I1565 x TGM009", "I1565 × TGM009 (Blätterhöhle ctrl)"),
        ("I1565 x OST003", "I1565 × OST003 (Blätterhöhle ctrl)"),
        ("DRI001 x OST003", "DRI001 × OST003 (Drigge Meso ctrl)"),
        ("DRI001 x OST002", "DRI001 × OST002 (Drigge Meso ctrl)"),
        ("DRI001 x I1565", "DRI001 × I1565 (ctrl × ctrl)"),
        ("DRI001 x TGM009", "DRI001 × TGM009 (Drigge Meso ctrl)"),
        ("I1565 x OST002", "I1565 × OST002 (Blätterhöhle ctrl)"),
    ]
    pmap = {r["pair"]: r for r in ps}
    y_pos = np.arange(len(order))
    s8 = [float(pmap[k]["ancibd_sum8_cm"]) for k, _ in order]
    s12 = [float(pmap[k]["ancibd_sum12_cm"]) for k, _ in order]
    labels_a = [lbl for _, lbl in order]
    c8, c12, hatches = [], [], []
    for k, _ in order:
        if "I1565" in k or "DRI001" in k:
            c8.append("#cbd5e1"); c12.append("#64748b")
            hatches.append("//" if "OST001" in k else "")
        elif "OST001" in k:
            c8.append("#93c5fd"); c12.append("#3b82f6")
            hatches.append("//")
        else:
            c8.append("#5eead4"); c12.append("#0f766e")
            hatches.append("")

    for i in range(len(order)):
        ax_a.barh(y_pos[i], s8[i], height=0.72, color=c8[i], edgecolor="#334155", linewidth=0.5, hatch=hatches[i])
        ax_a.barh(y_pos[i], s12[i], height=0.72, color=c12[i], edgecolor="#0f172a", linewidth=0.5, hatch=hatches[i])
        mx = float(pmap[order[i][0]]["ancibd_max_cm"])
        s8_disp = s8[i] + 1e-6
        txt = f"{s8_disp:.1f} cM" if s8[i] > 0 else "0.0 cM"
        if s12[i] > 0 and i < 3:
            txt = f"{s8_disp:.1f} cM (max {mx:.1f})"
        ax_a.text(s8[i] + 8, y_pos[i], txt, va="center", ha="left", fontsize=8.0, color="#0f172a")

    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels(labels_a, fontsize=8.4)
    ax_a.invert_yaxis()
    ax_a.set_xlim(0, 680)
    ax_a.set_xlabel("Density-filtered diploid ancIBD total (cM, >= 220 SNPs/cM)")
    ax_a.set_title("A. Diploid ancIBD: Ostorf–Tangermünde vs. WHG Controls")
    ax_a.axhline(2.5, color="#94a3b8", ls="--", lw=0.8)
    ax_a.axhline(5.5, color="#94a3b8", ls="--", lw=0.8)
    leg_a = [
        mpatches.Patch(facecolor="#0f766e", edgecolor="#0f172a", label="High-cov focal (>=12 cM)"),
        mpatches.Patch(facecolor="#5eead4", edgecolor="#334155", label="High-cov focal (8–12 cM)"),
        mpatches.Patch(facecolor="#3b82f6", edgecolor="#0f172a", hatch="//", label="*OST001 low-cov (GP99=27%)"),
        mpatches.Patch(facecolor="#64748b", edgecolor="#0f172a", label="WHG controls (I1565, DRI001)"),
    ]
    ax_a.legend(handles=leg_a, loc="lower right", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.92)

    # --- Panel B: Diploid ancIBD Karyogram Colored by Phased WHG vs EEF Ancestry ---
    ax_b = fig.add_subplot(gs[0, 1])
    pt = read_tsv(MOD_B / "stage3_phased_tract_ancestry.tsv")
    pair_offsets = {
        "OST002 x OST003": -0.24,
        "OST003 x TGM009": 0.0,
        "OST002 x TGM009": 0.24,
    }
    anc_colors = {
        "WHG": "#0f766e",
        "MIXED_OR_RECOMB": "#d97706",
        "EEF": "#dc2626",
    }
    for ch in range(1, 23):
        ax_b.plot([0, CHR_LEN_CM[ch]], [ch, ch], color="#e2e8f0", lw=5.5, solid_capstyle="round", zorder=1)
    for r in pt:
        p = r["pair"]
        if p not in pair_offsets:
            continue
        ch = int(r["chrom"])
        s_cm, e_cm = float(r["start_cm"]), float(r["end_cm"])
        col = anc_colors.get(r["shared_hap_ancestry"], "#475569")
        y = ch + pair_offsets[p]
        ax_b.plot([s_cm, e_cm], [y, y], color=col, lw=3.0, solid_capstyle="butt", zorder=3)

    # Highlight the two 3-way chr7 transitive overlap cores directly in data coordinates
    for s_ov, e_ov in [(80.39, 85.66), (136.87, 146.43)]:
        rect = mpatches.Rectangle(
            (s_ov, 6.52), e_ov - s_ov, 0.96,
            facecolor="#f43f5e", edgecolor="#e11d48", alpha=0.22, lw=0.75, zorder=2,
        )
        ax_b.add_patch(rect)
    ax_b.annotate(
        "chr2: 29.1 cM (WHG)\nOST003×TGM009", xy=(162, 2.0), xytext=(222, 3.8),
        fontsize=7.6, color="#0f172a", arrowprops=dict(arrowstyle="->", lw=0.8, color="#334155"),
    )
    ax_b.annotate(
        "Two 3-way chr7 cores\n(80–86 & 137–146 cM)", xy=(146, 7.0), xytext=(194, 8.6),
        fontsize=7.5, color="#9f1239", arrowprops=dict(arrowstyle="->", lw=0.8, color="#9f1239"),
    )
    ax_b.annotate(
        "chr11: 16.2 cM\n(95% WHG)", xy=(79, 11.0), xytext=(186, 11.8),
        fontsize=7.6, color="#0f172a", arrowprops=dict(arrowstyle="->", lw=0.8, color="#334155"),
    )

    ax_b.set_yticks(range(1, 23))
    ax_b.set_yticklabels([f"chr{c}" for c in range(1, 23)], fontsize=7.6)
    ax_b.set_ylim(22.9, 0.1)
    ax_b.set_xlim(0, 315)
    ax_b.set_xlabel("Genetic position (cM) — tracks top→bottom: OST002×003, OST003×TGM009, OST002×TGM009")
    ax_b.set_title("B. Autosomal ancIBD (>= 8 cM) by Phased Shared-Haplotype Ancestry")
    leg_b = [
        mpatches.Patch(color="#0f766e", label="WHG haplotype (>= 70%; 9/10 in OST003×TGM009)"),
        mpatches.Patch(color="#d97706", label="Mixed / recombined WHG+EEF (30–70%)"),
        mpatches.Patch(color="#dc2626", label="EEF haplotype (<= 30%; 0 observed)"),
    ]
    ax_b.legend(handles=leg_b, loc="lower right", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.92)

    # --- Panel C: Imputation-Free Raw-BAM Validation (R_tv and >=2x TV IBS0) ---
    ax_c = fig.add_subplot(gs[1, 0])
    rb = read_tsv(MOD_B / "stage3_raw_bam_verification.tsv")
    rb_map = {(r["pair"], r["region"]): r for r in rb}
    tg8 = {r["pair"]: r for r in read_tsv(MOD_B / "stage3_tgm008_raw_audit.tsv")}
    c_pairs = ["OST002 x OST003", "OST003 x TGM009", "OST002 x TGM009"]
    c_lbls = [
        "OST002 × OST003\n(Ostorf, 4th deg)",
        "OST003 × TGM009\n(125 km, 5th–6th)",
        "OST002 × TGM009\n(125 km, 5th–6th)",
    ]
    x = np.arange(len(c_pairs))
    w = 0.34
    in_ibs = [float(rb_map[(p, "INSIDE_GE8")]["raw_ibs0_2x_tv_pct"]) for p in c_pairs]
    out_ibs = [float(rb_map[(p, "OUTSIDE")]["raw_ibs0_2x_tv_pct"]) for p in c_pairs]
    in_rtv = [float(rb_map[(p, "INSIDE_GE8")]["raw_R_tv"]) for p in c_pairs]
    out_rtv = [float(rb_map[(p, "OUTSIDE")]["raw_R_tv"]) for p in c_pairs]

    ax_c.bar(x - w / 2, in_ibs, width=w, color="#0f766e", edgecolor="#0f172a", label="Inside >= 8 cM ancIBD tracts")
    ax_c.bar(x + w / 2, out_ibs, width=w, color="#94a3b8", edgecolor="#334155", label="Outside called tracts (genome bg)")
    for i in range(len(c_pairs)):
        ax_c.text(
            x[i] - w / 2, in_ibs[i] + 0.35, f"{in_ibs[i]:.2f}%\n(R={in_rtv[i]:.2f})",
            ha="center", va="bottom", fontsize=7.8, color="#0f766e", fontweight="bold",
        )
        ax_c.text(
            x[i] + w / 2, out_ibs[i] + 0.35, f"{out_ibs[i]:.2f}%\n(R={out_rtv[i]:.2f})",
            ha="center", va="bottom", fontsize=7.8, color="#334155",
        )

    ax_c.set_xticks(x)
    ax_c.set_xticklabels(c_lbls, fontsize=8.8)
    ax_c.set_ylim(0, 14.6)
    ax_c.set_ylabel("Imputation-free raw-BAM >= 2× TV IBS0 (%)")
    ax_c.set_title("C. Imputation-Free Raw-BAM Validation (Inside vs. Outside Tracts)")
    ax_c.legend(loc="upper right", fontsize=8.0, frameon=True, facecolor="white")
    ax_c.text(
        0.02, 0.94,
        f"Unrelated Tangermünde farmer TGM008 × TGM009:\nraw OH = {tg8['TGM008 x TGM009']['oh_pct_tv']}% TV (vs. 22.6% I1565, 21.8% DRI001)",
        transform=ax_c.transAxes, fontsize=7.8, va="top", color="#475569",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8fafc", edgecolor="#cbd5e1"),
    )

    # --- Panel D: Enclave Demography (WHG f4-ratio vs Imputation-Free hapROH) ---
    ax_d = fig.add_subplot(gs[1, 1])
    anc = {r["genetic_id"]: r for r in read_tsv(MOD_A / "genome_ancestry_f4.tsv")}
    roh = {r["genetic_id"]: r for r in read_tsv(MOD_A / "aadr_haproh_summary.tsv")}
    pts = [
        ("OST003.AG", "OST003 (Ostorf)", "#0f766e", "o", (-28, 9)),
        ("OST002.AG", "OST002 (Ostorf)", "#0f766e", "o", (-32, -15)),
        ("TGM009.AG", "TGM009 (Tangermünde)", "#0284c7", "D", (-102, -14)),
        ("I1565.AG", "I1565 (Blätterhöhle oWHG)", "#7c3aed", "s", (7, -3)),
        ("I1563.AG", "I1563 (Blätterhöhle MN)", "#7c3aed", "s", (7, -4)),
        ("I1590.AG", "I1590 (Blätterhöhle MN)", "#7c3aed", "s", (7, -2)),
        ("DRI001.AG", "DRI001 (Drigge Meso)", "#475569", "^", (-46, 10)),
        ("GFW004.AG", "GFW004 (Gr. Fredenw. Meso)", "#475569", "^", (-134, -4)),
        ("BDB001.AG", "BDB001 (Bad Dürrenb. Meso)", "#475569", "^", (-132, 4)),
        ("Kvarlov5164.AG", "Kvärlöv (Sweden TRB)", "#94a3b8", "v", (7, -2)),
        ("NEO25.SG", "NEO25 (Denmark TRB)", "#94a3b8", "v", (7, -4)),
    ]
    for gid, lbl, col, mk, (dx, dy) in pts:
        if gid not in anc or gid not in roh:
            continue
        xv = float(anc[gid]["whg_alpha_all"]) * 100.0
        yv = float(roh[gid]["sum_roh_ge4_cm"])
        sz = 85 if gid in ("OST003.AG", "OST002.AG", "TGM009.AG") else 55
        ax_d.scatter(xv, yv, c=col, marker=mk, s=sz, edgecolors="#0f172a", linewidths=0.7, zorder=4)
        ax_d.annotate(
            lbl, (xv, yv), xytext=(dx, dy), textcoords="offset points", fontsize=7.8,
            fontweight=("bold" if gid in ("OST003.AG", "OST002.AG", "TGM009.AG") else "normal"),
            color="#0f172a",
        )

    tg8_whg = float(anc["TGM008.AG"]["whg_alpha_all"]) * 100.0
    ax_d.axvline(tg8_whg, color="#94a3b8", ls=":", lw=1.2)
    ax_d.text(
        tg8_whg + 1.4, 98, "TGM008 (29% WHG,\nunrelated farmer)",
        fontsize=7.6, color="#475569", va="center",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8fafc", edgecolor="#cbd5e1", alpha=0.92),
    )

    ax_d.set_xlim(16, 107)
    ax_d.set_ylim(-10, 188)
    ax_d.set_xlabel("Genome-wide WHG ancestry proportion (%, f4-ratio vs. Anatolia_N)")
    ax_d.set_ylabel("Official imputation-free hapROH >= 4 cM (cM)")
    ax_d.set_title("D. Late Neolithic Forager Enclave Demography (WHG vs. ROH)")
    leg_d = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#0f766e", markeredgecolor="#0f172a", markersize=7, label="Ostorf LN"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#0284c7", markeredgecolor="#0f172a", markersize=7, label="Tangermünde TGM009"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#7c3aed", markeredgecolor="#0f172a", markersize=7, label="Blätterhöhle MN"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#475569", markeredgecolor="#0f172a", markersize=7, label="German Mesolithic"),
        plt.Line2D([0], [0], marker="v", color="w", markerfacecolor="#94a3b8", markeredgecolor="#0f172a", markersize=7, label="Scandinavian TRB farmers"),
    ]
    ax_d.legend(handles=leg_d, loc="upper left", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.92)

    fig.suptitle(
        "Study 62 — Diploid Genomic Dissection of the Ostorf–Tangermünde Late Neolithic Forager Kinship Network (125 km, ~3350–3100 calBCE)",
        fontsize=12.5, fontweight="bold", y=0.965,
    )

    out_png = FIG / "study62_ostorf_tangermunde.png"
    out_pdf = FIG / "study62_ostorf_tangermunde.pdf"
    fig.savefig(out_png, dpi=220)
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"Saved {out_png} and {out_pdf}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
