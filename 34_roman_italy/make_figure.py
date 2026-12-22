#!/usr/bin/env python3
"""Build publication summary figure for Study 34 (34_roman_italy):
  Panel A: Map of 187 focal + 2 med_anchor Italian burials (43 sites) and 36 Roman/Early Med Gaul bridge burials.
  Panel B: Primary adaptive kinship screen (z vs z_tv) for triggered controls, held low-overlap trigger, and positive distant leads.
  Panel C: Multi-method validation (Genetic Kinship all/TV LLR & 4-way pHMM spans) of the 9 distant-kinship pairs bridging Sant'Imbenia and the 10-person Collegno kindred.
"""
from __future__ import annotations

import csv
from collections import Counter, defaultdict
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def rd(name: str) -> list[dict]:
    with (OUT / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    people = rd("people.tsv")
    leads = rd("main_leads.tsv")
    distant = rd("distant_leads.tsv")
    clusters = rd("clusters.tsv")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.titlesize": 10.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.2), dpi=220, gridspec_kw={"width_ratios": [1.08, 1.02, 1.15]})
    fig.subplots_adjust(left=0.045, right=0.985, bottom=0.14, top=0.86, wspace=0.28)

    # --- Panel A: Geographic map of Italy (43 sites) + Alpine Gaul bridge ---
    ax = axes[0]
    kin_sites = set()
    for cl in clusters:
        for s in cl["sites"].split(";"):
            kin_sites.add(s)

    site_coords = defaultdict(list)
    site_group = {}
    for r in people:
        if r["group"] not in ("focal", "med_anchor", "ref_gaul"):
            continue
        if r["lat"] in ("", "..", "NA") or r["lon"] in ("", "..", "NA"):
            continue
        key = (r["group"] == "ref_gaul", r["site"])
        site_coords[key].append((float(r["lon"]), float(r["lat"])))
        site_group[key] = r["group"]

    # Plot Gaul bridge sites first (muted slate), then non-kin Italy (steel blue), then kin-bearing Italy (crimson)
    for (is_gaul, site), pts in sorted(site_coords.items()):
        lon = float(np.mean([x[0] for x in pts]))
        lat = float(np.mean([x[1] for x in pts]))
        n = len(pts)
        size = 24 + 14 * n
        if is_gaul:
            ax.scatter(lon, lat, s=size, c="#9aa5b1", alpha=0.65, edgecolors="#52606d", linewidths=0.6, zorder=2)
        elif site in kin_sites:
            ax.scatter(lon, lat, s=size, c="#c0392b", alpha=0.90, edgecolors="#641e16", linewidths=0.9, zorder=4)
        else:
            ax.scatter(lon, lat, s=size, c="#2b6cb0", alpha=0.72, edgecolors="#1a365d", linewidths=0.6, zorder=3)

    # Representative site annotations (carefully placed to avoid overlaps)
    labels = [
        ("Collegno", "Collegno (n=21)\n10+3 kin", (7.57, 45.08), (-3.8, 1.05)),
        ("Corona Moltana/ Zarau", "Corona Moltana (n=2)\n1st-deg pair", (8.76, 40.53), (-7.0, 1.55)),
        ("Sant' Imbenia", "Sant'Imbenia (n=4)\n3-member trio", (8.21, 40.61), (-7.3, -0.95)),
        ("Lilybaeum-Necropoli Monumentale", "Lilybaeum (n=13)\n3rd-deg pair", (12.43, 37.80), (1.6, -1.0)),
        ("Venosa", "Venosa (n=8*)\n2 pairs", (15.82, 40.96), (-0.4, -2.15)),
    ]
    for skey, text, (lon, lat), (dx, dy) in labels:
        ax.annotate(
            text, xy=(lon, lat), xytext=(lon + dx, lat + dy),
            fontsize=7.3, fontweight="bold", color="#7b241c",
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#c0392b", alpha=0.92, lw=0.7),
            arrowprops=dict(arrowstyle="-", color="#7b241c", lw=0.7, shrinkA=0, shrinkB=3),
            zorder=5,
        )
    # Mark Rome cluster and Gaul region cleanly
    ax.annotate(
        "Rome / Lazio sites\n(n=90*, 0 pairs)", xy=(12.48, 41.89), xytext=(13.6, 44.3),
        fontsize=7.3, color="#1a365d",
        bbox=dict(boxstyle="round,pad=0.22", fc="#f7fafc", ec="#2b6cb0", alpha=0.9, lw=0.7),
        arrowprops=dict(arrowstyle="-", color="#2b6cb0", lw=0.7),
        zorder=5,
    )
    ax.text(8.5, 48.2, "Roman/Early Med Gaul\nbridge (n=36, 0 Italy links)", fontsize=7.4, color="#3e4c59",
            bbox=dict(boxstyle="round,pad=0.22", fc="#f8fafc", ec="#9aa5b1", lw=0.7))

    # Legend proxies
    ax.scatter([], [], s=55, c="#c0392b", edgecolors="#641e16", label="Italy kin-bearing sites (5)")
    ax.scatter([], [], s=55, c="#2b6cb0", edgecolors="#1a365d", label="Other Italy sites (38)")
    ax.scatter([], [], s=55, c="#9aa5b1", edgecolors="#52606d", label="Gaul bridge (36)")
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.2)

    ax.set_xlim(-1.0, 19.8)
    ax.set_ylim(36.0, 50.0)
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    ax.set_title("A. Study 34 Corridor & Kin-Bearing Sites")
    ax.grid(alpha=0.2, linestyle="--")

    # --- Panel B: Adaptive Kinship Screen (z vs z_tv) ---
    ax = axes[1]
    ax.axvline(4.43, color="#718096", linestyle="--", lw=0.9, zorder=1)
    ax.axhline(2.0, color="#718096", linestyle="--", lw=0.9, zorder=1)

    for r in leads:
        if r["pair_role"] != "focal" or r["z"] == "NA":
            continue
        z, zt = float(r["z"]), float(r["z_tv"])
        trig = r["trigger"] == "1"
        rec = r["recorded"] != "-"
        repro = (r["joint"] == "1" and r["priority_votes_fwd"] != "NA" and int(r["priority_votes_fwd"]) >= 11)
        if trig and rec and repro:
            ax.scatter(z, zt, s=46, c="#1e8449", edgecolors="#145a32", linewidths=0.7, zorder=4)
        elif trig and rec and not repro:
            ax.scatter(z, zt, s=52, marker="s", c="#d68910", edgecolors="#7e5109", linewidths=0.8, zorder=4)
        elif trig and not rec:
            ax.scatter(z, zt, s=60, marker="^", c="#8e44ad", edgecolors="#4a235a", linewidths=0.8, zorder=5)
        elif not trig and rec:
            ax.scatter(z, zt, s=64, marker="D", c="#2980b9", edgecolors="#154360", linewidths=0.9, zorder=5)

    # Overlay positive distant pairs (excluding CL145xCL92 already plotted as diamond)
    for r in distant:
        if (r["a"], r["b"]) == ("CL145", "CL92"):
            continue
        is_pos = float(r["common_4way_longest_cm"]) >= 12.0 or (float(r["gk_all_llr"]) >= 15.0 and float(r["gk_tv_llr"]) >= 8.0)
        z, zt = float(r["z"]), float(r["z_tv"])
        if is_pos:
            ax.scatter(z, zt, s=48, marker="o", facecolors="#e74c3c", edgecolors="#78281f", linewidths=0.8, zorder=4)
        else:
            ax.scatter(z, zt, s=28, marker="x", c="#95a5a6", linewidths=0.9, zorder=2)

    # Clean annotations on key points (wide open lower-right / mid-left space)
    ann_b = [
        ("R11833×R11834\n(44.8 cM 4-way)", (5.58, 4.55), (21.5, 2.3)),
        ("CL145×CL92\n(ctrl r=0.956)", (6.57, 5.36), (21.5, 6.2)),
        ("CL93×CL97\n(held: r11<0)", (5.60, 3.63), (21.5, -1.1)),
        ("Venosa pairs\n(16k/29k SNPs)", (7.5, 3.6), (23.0, 10.6)),
        ("Collegno 1st-deg\n& Corona Moltana", (36.5, 28.0), (14.5, 21.5)),
    ]
    for txt, xy, xytext in ann_b:
        ax.annotate(
            txt, xy=xy, xytext=xytext, fontsize=7.2,
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#cbd5e0", lw=0.7, alpha=0.92),
            arrowprops=dict(arrowstyle="-", color="#4a5568", lw=0.7),
            zorder=6,
        )

    # Legend proxies
    ax.scatter([], [], s=42, c="#1e8449", edgecolors="#145a32", label="Exported ctrl links (22)")
    ax.scatter([], [], s=46, marker="s", c="#d68910", edgecolors="#7e5109", label="Sparse-overlap ctrls (2)")
    ax.scatter([], [], s=50, marker="D", c="#2980b9", edgecolors="#154360", label="Sub-thresh ctrl (1: CL145×CL92)")
    ax.scatter([], [], s=48, marker="^", c="#8e44ad", edgecolors="#4a235a", label="Held trigger (1: CL93×CL97)")
    ax.scatter([], [], s=42, c="#e74c3c", edgecolors="#78281f", label="Positive distant leads (8 unannot.)")
    ax.scatter([], [], s=32, marker="x", c="#95a5a6", label="Null distant noms (6)")
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.9)

    ax.set_xlim(-2.5, 44.5)
    ax.set_ylim(-1.8, 34.5)
    ax.set_xlabel("All-marker adaptive Z (main fit)")
    ax.set_ylabel("Transversion adaptive Z (main fit)")
    ax.set_title("B. Adaptive Screen & Distant Review")
    ax.grid(alpha=0.2, linestyle="--")

    # --- Panel C: 9 Positive Distant-Kinship Pairs (GK LLR all vs TV + 4-way spans) ---
    ax = axes[2]
    pos_dist = [
        r for r in distant
        if float(r["common_4way_longest_cm"]) >= 12.0 or (float(r["gk_all_llr"]) >= 15.0 and float(r["gk_tv_llr"]) >= 8.0)
    ]
    pos_dist.sort(key=lambda r: float(r["gk_all_llr"]))

    y_pos = np.arange(len(pos_dist))
    h = 0.36
    all_llr = [float(r["gk_all_llr"]) for r in pos_dist]
    tv_llr = [float(r["gk_tv_llr"]) for r in pos_dist]
    ylabels = []
    for r in pos_dist:
        tag = " [ctrl]" if (r["a"], r["b"]) == ("CL145", "CL92") else (" [Sard.]" if r["a"].startswith("R118") else "")
        ylabels.append(f"{r['a']}×{r['b']}{tag}")

    ax.barh(y_pos + h / 2, all_llr, height=h, color="#2b6cb0", alpha=0.88, label="GK LLR (all markers)")
    ax.barh(y_pos - h / 2, tv_llr, height=h, color="#d97706", alpha=0.88, label="GK LLR (transversions)")

    for i, r in enumerate(pos_dist):
        w4 = float(r["common_4way_longest_cm"])
        loco = f"{r['loco_all_same']}/{r['loco_tv_same']}"
        note = f"4w:{w4:.1f}cM | LOCO {loco}" if w4 >= 12.0 else f"LOCO {loco}"
        ax.text(max(all_llr[i], tv_llr[i]) + 1.4, y_pos[i], note, va="center", fontsize=7.0, color="#1a202c")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(ylabels, fontsize=7.7)
    ax.set_xlim(0, 148)
    ax.set_xlabel("Genetic Kinship log-likelihood ratio (vs. unrelated)")
    ax.set_title("C. Distant-Kinship Validation (9 Positive Pairs)")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.2)
    ax.grid(axis="x", alpha=0.22, linestyle="--")

    fig.suptitle(
        "Study 34 — Roman & Late Antique Italy (187 focal + 2 med_anchor, 43 sites) & Alpine Gaul Bridge (36)",
        fontsize=11.3, fontweight="bold", y=0.96,
    )
    fig.text(
        0.5, 0.02,
        "*Includes R68.SG (Rome/ANAS) and VEN015.AG (Venosa) scored as med_anchor (0 links to Italy focal; preserved in live mediterranean panel). "
        "Zero cross-site (>=10 km) or Italy×Gaul triggered pairs across 34,893 scored pairs.",
        ha="center", fontsize=7.4, color="#4a5568",
    )

    for ext in ("png", "pdf"):
        out_p = FIG / f"roman_italy_summary.{ext}"
        fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print(f"Wrote {FIG / 'roman_italy_summary.png'} and .pdf")


if __name__ == "__main__":
    main()
