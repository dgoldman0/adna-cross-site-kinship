#!/usr/bin/env python3
"""Build 4-panel summary figure for Study 63 (Karasuk-3 True-Diploid Consensus-Template Snowball)."""
from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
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
        "font.size": 9.2,
        "axes.titlesize": 10.8,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig = plt.figure(figsize=(17.6, 11.6), dpi=220)
    gs_top = fig.add_gridspec(1, 3, width_ratios=[1.12, 0.72, 1.85], wspace=0.52, left=0.095, right=0.98, top=0.895, bottom=0.545)
    gs_bot = fig.add_gridspec(1, 2, width_ratios=[1.08, 1.0], wspace=0.22, left=0.075, right=0.98, top=0.455, bottom=0.065)

    # =========================================================================
    # Panel A1: Karasuk-3 Diploid Mendelian QC
    # =========================================================================
    ax_a1 = fig.add_subplot(gs_top[0, 0])
    qc_rows = read_tsv(OUT / "karasuk3_diploid_qc.tsv")
    pair_rows = [r for r in qc_rows if r["record_type"] == "mendelian_pair"]
    pair_labels = [r["role_or_relation"] for r in pair_rows][::-1]
    pair_oh = [float(r["pair_oh_pct"]) for r in pair_rows][::-1]
    pair_colors = []
    for lbl in pair_labels:
        if "Father x Mother" in lbl:
            pair_colors.append("#b2182b")
        elif "Son1 x Son2" in lbl:
            pair_colors.append("#d95f02")
        else:
            pair_colors.append("#1f78b4")

    y_pos = np.arange(len(pair_labels))
    bars = ax_a1.barh(y_pos, pair_oh, color=pair_colors, height=0.60, edgecolor="none")
    ax_a1.set_yticks(y_pos)
    ax_a1.set_yticklabels(pair_labels, fontsize=8.8)
    ax_a1.set_xlabel("Autosomal Opposite Homozygotes (%)")
    ax_a1.set_xlim(0, 5.1)
    ax_a1.set_title("A1. Karasuk-3 .DG Mendelian QC", loc="left", pad=8)
    ax_a1.grid(axis="x", linestyle="--", alpha=0.35)
    for b, v in zip(bars, pair_oh):
        ax_a1.text(v + 0.09, b.get_y() + b.get_height() / 2, f"{v:.2f}%", va="center", fontsize=8.3)
    ax_a1.text(
        0.97, 0.96,
        "4 true diploids (11.5–27.5×)\nHet rate: 14.1%–15.2%\n.DG vs .SG conc:\n99.72%–99.77%",
        transform=ax_a1.transAxes, ha="right", va="top", fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f4f6f8", edgecolor="#ccd4dc"),
    )

    # =========================================================================
    # Panel A2: Positive Control I3951.SG (Paternal Grandmother)
    # =========================================================================
    ax_a2 = fig.add_subplot(gs_top[0, 1])
    ctrl_rows = read_tsv(OUT / "arm_a_control_i3951.tsv")
    c_hits = [int(r["n_two_half_hits"]) for r in ctrl_rows]
    c_medz = [float(r["median_full_z"]) for r in ctrl_rows]
    x_c = np.arange(len(c_hits))
    cbars = ax_a2.bar(x_c, c_hits, width=0.52, color=["#1b9e77", "#7570b3"])
    ax_a2.set_xticks(x_c)
    ax_a2.set_xticklabels(["Paternal\n(PAT)", "Maternal\n(MAT)"], fontsize=8.9)
    ax_a2.set_ylabel("Two-Half Hits (of 2,744 loci)")
    ax_a2.set_ylim(0, 1050)
    ax_a2.set_title("A2. Control I3951.SG (Pat. GM)", loc="left", pad=8)
    ax_a2.grid(axis="y", linestyle="--", alpha=0.35)
    for b, h, z in zip(cbars, c_hits, c_medz):
        ax_a2.text(
            b.get_x() + b.get_width() / 2, h + 18,
            f"{h}\n(med Z={z:.1f})", ha="center", va="bottom", fontsize=8.2, fontweight="bold",
        )
    ax_a2.annotate(
        "5.9× PAT\nspecificity",
        xy=(0.24, 835), xytext=(0.76, 720),
        arrowprops=dict(arrowstyle="->", color="#333333", lw=1.0),
        fontsize=8.3, fontweight="bold", color="#1b5e4a", ha="center",
    )

    # =========================================================================
    # Panel B: Arm B Clean Euchromatic & Rank-#1 Enrichment Across 32 Panels
    # =========================================================================
    ax_b = fig.add_subplot(gs_top[0, 2])
    enr = read_tsv(OUT / "arm_b_panel_enrichment.tsv")
    enr_map = {r["panel"]: r for r in enr}

    featured = [
        ("pontic_volga_steppe_ba", "Pontic–Volga Steppe BA (813)"),
        ("xinjiang", "Xinjiang BA / Chemurchek (153)"),
        ("central_europe_steppe_ba", "Central Europe Steppe BA (746)"),
        ("iron_age_nw_europe", "Iron Age NW Europe (1,132)"),
        ("medieval_nw_europe", "Medieval NW Europe (861)"),
        ("central_europe_neolithic_ca", "Central Europe Neo/CA (704)"),
        ("slavic_period", "Slavic Period (492)"),
        ("viking_scandinavia", "Viking Scandinavia (575)"),
        ("carpathian_migration", "Carpathian Migration (1,523)"),
        ("americas", "Americas — neg. ctrl (1,223)"),
    ]
    feat_keys = {k for k, _ in featured}
    other_n = sum(int(r["n_profiles"]) for r in enr if r["panel"] not in feat_keys)
    other_clean = sum(int(r["clean_hits"]) for r in enr if r["panel"] not in feat_keys)
    other_rk1 = sum(int(r["clean_rank1"]) for r in enr if r["panel"] not in feat_keys)
    other_mc = sum(int(r["multichr_ind_rank_le3"]) for r in enr if r["panel"] not in feat_keys)

    labels_b = [lbl for _, lbl in featured] + [f"Other 22 panels pooled ({other_n:,})"]
    clean_rates = [float(enr_map[k]["clean_per_1k"]) for k, _ in featured] + [1000.0 * other_clean / other_n]
    rk1_rates = [float(enr_map[k]["rank1_per_1k"]) for k, _ in featured] + [1000.0 * other_rk1 / other_n]
    mc_counts = [int(enr_map[k]["multichr_ind_rank_le3"]) for k, _ in featured] + [other_mc]

    labels_b = labels_b[::-1]
    clean_rates = clean_rates[::-1]
    rk1_rates = rk1_rates[::-1]
    mc_counts = mc_counts[::-1]

    yb = np.arange(len(labels_b))
    ax_b.barh(yb, clean_rates, height=0.66, color="#9ecae1", label="Clean euchromatic hits / 1,000 profiles")
    ax_b.barh(yb, rk1_rates, height=0.66, color="#08519c", label="Rank #1 of 11,503 / 1,000 profiles")
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels(labels_b, fontsize=8.5)
    ax_b.set_xlabel("Clean Continuous Hits per 1,000 Profiles (2,744 loci)")
    ax_b.set_xlim(0, 620)
    ax_b.set_title("B. Sharp Steppe & Chemurchek Enrichment Across 32 Panels", loc="left", pad=8)
    ax_b.grid(axis="x", linestyle="--", alpha=0.35)
    for y_i, cr, r1, mc in zip(yb, clean_rates, rk1_rates, mc_counts):
        mc_txt = f" [{mc} multi-chr]" if mc > 0 else ""
        ax_b.text(
            cr + 7, y_i, f"{cr:.1f} ({r1:.1f} r#1){mc_txt}", va="center", fontsize=7.9,
            fontweight=("bold" if mc >= 5 else "normal"),
            color=("#08306b" if mc >= 5 else "#333333"),
        )
    ax_b.legend(loc="lower right", frameon=True, fontsize=8.1)
    ax_b.text(
        0.98, 0.36,
        "Multi-chr (>=2 chrs, rank<=3):\n62 / 63 (98.4%) in Steppe / Xinjiang\nvs. 1 / 9,791 in other 29 panels",
        transform=ax_b.transAxes, ha="right", va="bottom", fontsize=8.1, fontweight="bold",
        color="#08306b",
        bbox=dict(boxstyle="round,pad=0.38", facecolor="#eef5fb", edgecolor="#7aa7d6"),
    )

    # =========================================================================
    # Panel C: Chronology & Parental Asymmetry of 63 Multi-Chromosome Carriers
    # =========================================================================
    ax_c = fig.add_subplot(gs_bot[0, 0])
    mc_rows = read_tsv(OUT / "arm_b_multichr_carriers.tsv")

    panel_colors = {
        "pontic_volga_steppe_ba": "#c0392b",
        "central_europe_steppe_ba": "#2980b9",
        "xinjiang": "#27ae60",
        "iron_age_nw_europe": "#7f8c8d",
    }
    bias_markers = {"PAT_only": "^", "MAT_only": "v", "both": "o"}

    ax_c.axvspan(-2757, -2529, color="#f9e79f", alpha=0.55, zorder=0)
    ax_c.axvline(-2757, color="#b7950b", linestyle="--", lw=0.9, zorder=1)
    ax_c.text(
        -2643, 55.6, "Karasuk-3\n.DG family", ha="center", va="top", fontsize=7.8,
        color="#7d6608", fontweight="bold",
    )

    seen_xy: Counter[tuple[int, int]] = Counter()
    coords: dict[str, tuple[float, float]] = {}
    for r in mc_rows:
        x = float(r["mean_ce"])
        y = float(r["total_cm"])
        key = (int(round(x / 30.0)), int(round(y)))
        j = seen_xy[key]
        seen_xy[key] += 1
        y_plot = y + (j % 3 - 1) * 0.45 if j > 0 else y
        coords[r["target_id"]] = (x, y_plot)
        col = panel_colors.get(r["panel"], "#555555")
        mk = bias_markers.get(r["parental_bias"], "o")
        sz = 44 + 16 * (int(r["n_chroms"]) - 2)
        ax_c.scatter(x, y_plot, c=col, marker=mk, s=sz, alpha=0.88, edgecolors="#222222", linewidths=0.55, zorder=3)

    # Clean non-overlapping callouts with explicit alignments
    callouts = {
        "I32851.TW": ("I32851 Evdyk-1 (5ch, 52cM)", (-3830, 52.8), "left"),
        "I24090.AG": ("I24090 Krivyansky-9 (4ch PAT)", (-3830, 48.2), "left"),
        "I12168.AG.TW": ("I12168 Znamianka (4ch)", (-3830, 44.0), "left"),
        "I6730.SG": ("I6730 Leschevo (4ch, 4/4 r#1)", (-3830, 39.8), "left"),
        "I33307.TW": ("I33307\nVolga-Chogray (-3627)", (-3580, 31.8), "left"),
        "VS5001.AG": ("VS5001 Vinsady-5\n(-3701, PAT)", (-3870, 26.0), "left"),
        "I5126.SG": ("I5126 Hungary (4ch, 6/6 r#1)", (-2380, 50.0), "left"),
        "I10567.AG": ("I10567 Balkin (3ch MAT)", (-2380, 39.5), "left"),
        "C1707.AG": ("C1707 Bolati (Xinjiang)", (-2440, 33.0), "left"),
        "C2048.AG": ("C2048 Chaganguole (Xinjiang)", (-2130, 29.5), "left"),
        "C1703.AG.SG": ("C1703 Tuoganbai (3ch)", (-2050, 23.0), "left"),
        "CGG_2_022443.SG": ("Bucy-le-Long\n(lone non-Steppe)", (-1180, 22.0), "left"),
    }
    for gid, (txt, (tx, ty), ha) in callouts.items():
        if gid in coords:
            gx, gy = coords[gid]
            ax_c.annotate(
                txt, xy=(gx, gy), xytext=(tx, ty), ha=ha, va="center",
                arrowprops=dict(arrowstyle="-", color="#555555", lw=0.72, shrinkA=2, shrinkB=4),
                fontsize=7.55, color="#1a1a1a", zorder=4,
            )

    ax_c.set_xlim(-3900, -320)
    ax_c.set_ylim(13.5, 57.0)
    ax_c.set_xlabel("Burial Mean Date (BCE / Negative CE)")
    ax_c.set_ylabel("Total Clean Shared cM (rank <= 3)")
    ax_c.set_title("C. Chronology & Parental Split of 63 Multi-Chromosome Carriers", loc="left", pad=8)
    ax_c.grid(True, linestyle="--", alpha=0.3)

    p_handles = [
        mpatches.Patch(color="#c0392b", label="Pontic–Volga Steppe (51)"),
        mpatches.Patch(color="#2980b9", label="Central Europe Steppe (6)"),
        mpatches.Patch(color="#27ae60", label="Xinjiang Chemurchek (5)"),
        mpatches.Patch(color="#7f8c8d", label="Iron Age NW Europe (1)"),
    ]
    m_handles = [
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#444444", markeredgecolor="#222222", markersize=6.5, label="PAT only"),
        plt.Line2D([0], [0], marker="v", color="w", markerfacecolor="#444444", markeredgecolor="#222222", markersize=6.5, label="MAT only"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#444444", markeredgecolor="#222222", markersize=6.5, label="Both sides"),
    ]
    leg1 = ax_c.legend(handles=p_handles, loc="upper right", fontsize=7.6, frameon=True, title="Panel", title_fontsize=7.8)
    ax_c.add_artist(leg1)
    ax_c.legend(handles=m_handles, loc="center right", bbox_to_anchor=(1.0, 0.56), fontsize=7.6, frameon=True, title="Side", title_fontsize=7.8)

    # =========================================================================
    # Panel D: Autosomal Map of Backward Steppe Tracts & 43 Three-Horizon Loci
    # =========================================================================
    ax_d = fig.add_subplot(gs_bot[0, 1])
    tracts_b = read_tsv(OUT / "arm_b_merged_tracts.tsv")
    three_h = read_tsv(OUT / "three_horizon_loci.tsv")
    hotspots = read_tsv(OUT / "arm_b_hotspot_audit.tsv")

    steppe_set = {"pontic_volga_steppe_ba", "central_europe_steppe_ba"}
    back_steppe = [t for t in tracts_b if t["panel"] in steppe_set and t["direction"] == "backward"]

    for ch in range(1, 23):
        y = 23 - ch
        ax_d.plot([0, CHR_LEN_CM[ch]], [y, y], color="#d9dfe5", lw=4.5, solid_capstyle="round", zorder=1)

    for h in hotspots:
        ch = int(h["chrom"])
        y = 23 - ch
        s, e = float(h["start_cm"]), float(h["end_cm"])
        if ch == 20 and s >= 48.0:
            ax_d.plot([s, e], [y, y], color="#888888", lw=5.2, alpha=0.55, solid_capstyle="butt", zorder=2)

    for t in back_steppe:
        ch = int(t["chrom"])
        y = 23 - ch
        s, e = float(t["start_cm"]), float(t["end_cm"])
        if t["side"] == "PAT":
            ax_d.plot([s, e], [y + 0.24, y + 0.24], color="#1f78b4", lw=2.0, alpha=0.42, zorder=3)
        else:
            ax_d.plot([s, e], [y - 0.24, y - 0.24], color="#e31a1c", lw=2.0, alpha=0.42, zorder=3)

    plotted_3h = set()
    for r in three_h:
        ch = int(r["chrom"])
        mid = 0.5 * (float(r["start_cm"]) + float(r["end_cm"]))
        side = r["side"]
        key = (ch, round(mid, 1), side)
        if key in plotted_3h:
            continue
        plotted_3h.add(key)
        y = (23 - ch) + (0.24 if side == "PAT" else -0.24)
        ax_d.scatter(mid, y, marker="D", s=26, color="#f1c40f", edgecolors="#7d4e00", linewidths=0.75, zorder=5)

    ax_d.annotate(
        "chr20:48–68 cM\nhotspot filtered",
        xy=(64, 23 - 20), xytext=(118, 23 - 19.6),
        arrowprops=dict(arrowstyle="->", color="#666666", lw=0.8),
        fontsize=7.5, color="#555555", va="center",
    )

    ax_d.set_yticks(range(1, 23))
    ax_d.set_yticklabels([f"chr{23 - y}" for y in range(1, 23)], fontsize=8.0)
    ax_d.set_xlim(-4, 295)
    ax_d.set_ylim(0.2, 22.9)
    ax_d.set_xlabel("Genetic Position (cM, GRCh37 2M_compatibility)")
    ax_d.set_title("D. Earlier Steppe Tracts (212) & 43 Three-Horizon Shared Loci", loc="left", pad=8)
    ax_d.grid(axis="x", linestyle="--", alpha=0.3)

    d_handles = [
        plt.Line2D([0], [0], color="#1f78b4", lw=2.4, label="Backward Steppe PAT tract"),
        plt.Line2D([0], [0], color="#e31a1c", lw=2.4, label="Backward Steppe MAT tract"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#f1c40f", markeredgecolor="#7d4e00",
                   markersize=6.2, label="3-horizon locus (Yamnaya+Afan.+K3; n=43 / 41 win)"),
        plt.Line2D([0], [0], color="#888888", lw=4.5, alpha=0.6, label="Filtered hotspot (>5 hits/win)"),
    ]
    ax_d.legend(handles=d_handles, loc="lower right", fontsize=7.6, frameon=True)

    fig.suptitle(
        "Study 63 — True-Diploid Consensus-Template Snowball from the Karasuk-3 Afanasievo Nuclear Family (~2757–2529 BCE)",
        fontsize=13.2, fontweight="bold", y=0.965,
    )
    fig.text(
        0.5, 0.935,
        "2,744 Mendelian-phased 8 cM templates scanned via scan_consensus.py against 53 unpaneled Afanasievo burials (Arm A) and 11,503 profiles across 32 panels (Arm B)",
        ha="center", fontsize=9.5, color="#444444",
    )

    out_png = FIG / "study63_karasuk3_consensus_snowball.png"
    out_pdf = FIG / "study63_karasuk3_consensus_snowball.pdf"
    fig.savefig(out_png, dpi=220)
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"Wrote {out_png} ({out_png.stat().st_size:,} B) and {out_pdf} ({out_pdf.stat().st_size:,} B)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
