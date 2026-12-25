#!/usr/bin/env python3
"""Build 4-panel publication summary figure for Study 60 (60_pontic_volga_steppe_ba)."""
from __future__ import annotations

from collections import Counter
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
from matplotlib.patches import Patch
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    people = [r for r in read_tsv(OUT / "people.tsv") if r["group"] == "focal"]
    ws = read_tsv(OUT / "within_site_baselines.tsv")
    s2 = read_tsv(OUT / "stage2_audit.tsv")
    sm = read_tsv(OUT / "panel_summary.tsv")[0]

    plt.rcParams.update({
        "font.size": 8.5,
        "axes.titlesize": 9.3,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.4,
        "xtick.labelsize": 7.7,
        "ytick.labelsize": 7.6,
        "legend.fontsize": 7.1,
        "figure.dpi": 180,
    })

    fig, axes = plt.subplots(2, 2, figsize=(12.8, 8.9), constrained_layout=True)

    # --- Panel A: Geographic & UDG Composition of 813 Unique Focal Profiles ---
    ax = axes[0, 0]
    ctry_all = Counter(r["country"] for r in people)
    ctry_treated = Counter(r["country"] for r in people if r["tv_only_guard"] == "0")
    ctry_minus = Counter(r["country"] for r in people if "minus" in r["udg"].lower())
    ctry_unrec = Counter(r["country"] for r in people if r["tv_only_guard"] == "1" and "minus" not in r["udg"].lower())

    ctrys = [c for c, _ in ctry_all.most_common()]
    y_a = np.arange(len(ctrys))[::-1]
    v_tr = np.array([ctry_treated[c] for c in ctrys])
    v_mn = np.array([ctry_minus[c] for c in ctrys])
    v_un = np.array([ctry_unrec[c] for c in ctrys])

    ax.barh(y_a, v_tr, height=0.52, color="#2e8b57", label=f"UDG-treated half/plus/USER ({int(v_tr.sum())})")
    ax.barh(y_a, v_mn, height=0.52, left=v_tr, color="#c85a32", label=f"UDG=minus ({int(v_mn.sum())})")
    ax.barh(y_a, v_un, height=0.52, left=v_tr + v_mn, color="#5b8db8", label=f"UDG unrecorded shotgun ({int(v_un.sum())})")
    for yi, tot in zip(y_a, v_tr + v_mn + v_un):
        ax.text(tot + 8, yi, str(int(tot)), va="center", ha="left", fontsize=8.2, fontweight="bold")
    ax.set_yticks(y_a)
    ax.set_yticklabels(ctrys, fontsize=8.5)
    ax.set_xlim(0, max(v_tr + v_mn + v_un) * 1.18)
    ax.set_xlabel("Unique focal individuals (9936–821 BCE, lon < 60°E, n = 813)")
    ax.set_title("A. Cohort Composition & UDG Guard (813 Unique Profiles)")
    ax.legend(loc="lower right", frameon=True, framealpha=0.92)
    ax.grid(axis="x", linestyle=":", alpha=0.45)

    # --- Panel B: Within-Site Baseline Audit (Top 16 Sites, n >= 9) ---
    ax = axes[0, 1]
    ws_plot = [
        r for r in ws
        if r["main_median_ratio_all"] != "NA" and int(r["n_focal"]) >= 9
    ][:16]
    y_b = np.arange(len(ws_plot))[::-1]
    med_all = [float(r["main_median_ratio_all"]) for r in ws_plot]
    med_tv = [float(r["main_median_ratio_tv"]) for r in ws_plot]
    short_site_map = {
        "Ekaterinovskiy-Mys": "Ekaterinovskiy-Mys",
        "Yuzhny Oleniy Ostrov": "Yuzhny Oleniy Ost.",
        "Komsomolec 1-Marfa": "Komsomolec-1",
        "Bolshoy-Oleniy-Ostrov": "Bolshoy-Oleniy-Ost.",
        "Golubaya-Krinitsa": "Golubaya-Krinitsa",
        "Vasilyevskiy kordon-17": "Vasilyevskiy K.-17",
    }
    site_lbls = [
        f"{short_site_map.get(r['site'], r['site'])} ({r['country'][:2]}, n={r['n_focal']})"
        for r in ws_plot
    ]

    ax.axvline(1.0, color="#444444", linestyle="--", linewidth=0.9, alpha=0.7)
    ax.axvline(0.990, color="#c85a32", linestyle=":", linewidth=1.0, alpha=0.85, label="Compression flag (0.990)")
    for yi, ma, mt in zip(y_b, med_all, med_tv):
        ax.plot([ma, mt], [yi, yi], color="#888888", linewidth=1.1, alpha=0.65, zorder=2)
    ax.scatter(med_all, y_b, color="#2b5c8f", s=32, zorder=3, label="Main all-SNP median")
    ax.scatter(med_tv, y_b, color="#d97724", marker="D", s=24, zorder=4, label="Main TV median")
    ax.set_yticks(y_b)
    ax.set_yticklabels(site_lbls, fontsize=7.2)
    ax.set_xlim(0.966, 1.007)
    ax.set_xlabel("Median within-site adjusted mismatch ratio")
    ax.set_title("B. Within-Site Baselines (Steppe Cemeteries vs. Arctic/HG)", fontsize=8.8)
    ax.legend(loc="center left", bbox_to_anchor=(0.01, 0.56), frameon=True, framealpha=0.94)
    ax.grid(axis="x", linestyle=":", alpha=0.45)

    # --- Panel C: 3-Tier Peer Sensitivity on Cross-Site, Arctic/HG & Cross-Panel Pairs ---
    ax = axes[1, 0]
    sens_keys = [
        ("ESY005.AG", "VS5001.AG", "Essentuk.–Vinsady (4.8 km)"),
        ("I29558.TW", "I33868.TW", "Peschany–V.-Manych (132.8 km)"),
        ("I11840.AG", "I6728.SG", "Kutuluk–N.-Orlyanka (75.1 km)"),
        ("I1450.AG", "I6728.SG", "Podlesny–N.-Orlyanka (79.5 km)"),
        ("I0357.AG", "I1450.AG", "Lopatino–Podlesny (55.8 km)"),
        ("I0243.AG", "I7671.AG", "Grachevka–Bobrovka (47.6 km)"),
        ("NIK001.AG", "VOR003.SG", "Volosovo–Voronkovo (58.4 km)"),
        ("BOO003.AG", "BOO005.AG", "Bolshoy-Oleniy (tv rescue)"),
        ("KAR001.SG", "NEO560.SG", "Karavaikha (tv rescue)"),
        ("AY2003.AG", "SA6004.AG", "Aygurskiy–Sharakh. (44.6 km)"),
        ("I11637.AG", "NEO687.SG", "Ural caves (360 yr drift)"),
        ("ILK003.AG", "RISE1250.SG", "Ilatka–Sandomierz (60↔58)"),
    ]
    s2_by = {tuple(sorted((r["a"], r["b"]))): r for r in s2}
    y_c = np.arange(len(sens_keys))[::-1]
    h = 0.26
    g_vals, l_vals, u_vals, lbls_c = [], [], [], []
    for a, b, tag in sens_keys:
        r = s2_by[tuple(sorted((a, b)))]
        g_vals.append(float(r["global_4way_cm"] or 0))
        l_vals.append(float(r["local_pv_4way_cm"] or 0))
        u_vals.append(float(r["local_pv_alludg_4way_cm"]) if r["local_pv_alludg_4way_cm"] != "" else np.nan)
        lbls_c.append(f"{a.split('.')[0]}×{b.split('.')[0]}\n{tag}")

    ax.barh(y_c + h, g_vals, height=h, color="#9ab8d3")
    ax.barh(y_c, l_vals, height=h, color="#2b5c8f")
    for yi, uv in zip(y_c - h, u_vals):
        if np.isfinite(uv):
            ax.barh(yi, uv, height=h, color="#c85a32")
    ax.axvline(12.0, color="#444444", linestyle=":", linewidth=0.9, alpha=0.75)
    ax.set_yticks(y_c)
    ax.set_yticklabels(lbls_c, fontsize=6.5)
    ax.set_xlim(0, 690)
    ax.set_xlabel("0-null 4-way TV IBD total (cM)")
    ax.set_title("C. Peer Sensitivity: Global vs. Local PV vs. Local PV All-UDG", fontsize=8.8)
    handles_c = [
        Patch(facecolor="#9ab8d3", label="Global non-minus (30 peers)"),
        Patch(facecolor="#2b5c8f", label="Local Pontic–Volga UDG+ (30 peers)"),
        Patch(facecolor="#c85a32", label="Local Pontic–Volga all-UDG (30 peers)"),
    ]
    ax.legend(handles=handles_c, loc="lower right", fontsize=6.7, frameon=True, framealpha=0.94)
    ax.grid(axis="x", linestyle=":", alpha=0.45)

    # --- Panel D: Portable Export & Link Tier Summary ---
    ax = axes[1, 1]
    tier_lbls = [
        "Main AK\n12 cM",
        "TV-only\nrescue",
        "Ctrl TV\n12 cM",
        "Stage-2\n4-way*",
        "Recorded\narms",
        "Stage-2\nlead arms",
        "Cross-panel\nbridges",
    ]
    tier_vals = [
        int(sm["panel_links_tier1_main"]),
        int(sm["panel_links_tier2a_tv_rescue"]),
        int(sm["panel_links_tier2b_ctrl_tv_win"]),
        int(sm["panel_links_tier3_stage2_4way"]),
        int(sm["evidence_arms_recorded"]),
        int(sm["evidence_arms_lead"]),
        int(sm["cross_panel_bridges"]),
    ]
    colors_d = ["#2b5c8f", "#d97724", "#5b8db8", "#2e8b57", "#7f8c8d", "#9b59b6", "#bdc3c7"]
    x_d = np.arange(len(tier_lbls))
    bars = ax.bar(x_d, tier_vals, color=colors_d, edgecolor="white", linewidth=0.6)
    for bar, val in zip(bars, tier_vals):
        ax.text(bar.get_x() + bar.get_width() / 2.0, val + 2.5, str(val), ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax.set_xticks(x_d)
    ax.set_xticklabels(tier_lbls, fontsize=7.0)
    ax.set_ylim(0, max(tier_vals) * 1.24)
    ax.set_ylabel("Pair count")
    ax.set_title(
        f"D. Portable Panel Export: {sm['panel_links_total']} Links, {sm['evidence_arms_total']} Arms ({sm['clusters_total']} Clusters)",
        fontsize=8.8,
    )
    ax.grid(axis="y", linestyle=":", alpha=0.45)
    summary_txt = (
        f"Focal people: {sm['focal_people']} ({sm['clustered_people']} in {sm['clusters_total']} clusters)\n"
        f"Cross-site links / arms: {sm['panel_links_cross_site']} / {sm['evidence_arms_cross_site']}\n"
        f"Duplicate clusters collapsed: {sm['within_cohort_duplicate_clusters']} | *13 FRE rescues\n"
        f"Trees: {sm['trees_before']} → {sm['trees_after']} (+{sm['trees_y_added']} Y, +{sm['trees_mt_added']} mt)"
    )
    ax.text(
        0.97, 0.94, summary_txt, transform=ax.transAxes, ha="right", va="top", fontsize=7.1,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8f9fa", edgecolor="#cccccc", alpha=0.95),
    )

    fig.suptitle(
        "Study 60 — Pontic–Volga Steppe & East European Forest (pontic_volga_steppe_ba, AADR v66.p1, 10000–801 BCE, lon < 60°E)",
        fontsize=10.6, fontweight="bold",
    )
    fig.savefig(FIG / "study60_pontic_volga_steppe_ba.png", dpi=180)
    fig.savefig(FIG / "study60_pontic_volga_steppe_ba.pdf")
    print("Wrote figures/study60_pontic_volga_steppe_ba.{png,pdf}")


if __name__ == "__main__":
    main()
