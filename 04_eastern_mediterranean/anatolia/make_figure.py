#!/usr/bin/env python3
"""Build publication summary figure for Phase 3 (04_eastern_mediterranean/anatolia):
  Panel A: Map of 79 focal + 3 med_anchor Roman/Byzantine Anatolia, Levant, and North Africa burials (24 sites).
  Panel B: Adaptive screen comparison (main fit vs focal_only sensitivity) showing how Bronze Age Levantine
           background modulates TellQarassa (syr005×syr013) and Ej-Jaouze (R12245×R12246) joint stability.
  Panel C: Multi-method distant-kinship validation highlighting QED-2×QED-4 (38.2 cM 4-way, 6/6 sub, 22/22 LOCO),
           Ej-Jaouze R12229×R12233 (34.1 cM 4-way, 6/6 sub), and Samantaş distant pairs.
"""
from __future__ import annotations

import csv
from collections import defaultdict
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
    main_leads = rd("main_leads.tsv")
    fo_leads = rd("focal_only_leads.tsv")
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

    fig, axes = plt.subplots(1, 3, figsize=(16.6, 5.2), dpi=220, gridspec_kw={"width_ratios": [1.14, 1.02, 1.12]})
    fig.subplots_adjust(left=0.045, right=0.985, bottom=0.14, top=0.86, wspace=0.29)

    # --- Panel A: Map of Anatolia, Levant, and Roman Algeria ---
    ax = axes[0]
    kin_sites = {s for cl in clusters for s in cl["sites"].split(";")}
    site_pts = defaultdict(list)
    for r in people:
        if r["group"] not in ("focal", "med_anchor"):
            continue
        if r["lat"] in ("", "..", "NA") or r["lon"] in ("", "..", "NA"):
            continue
        site_pts[r["site"]].append((float(r["lon"]), float(r["lat"])))

    for site, pts in sorted(site_pts.items()):
        lon = float(np.mean([x[0] for x in pts]))
        lat = float(np.mean([x[1] for x in pts]))
        n = len(pts)
        size = 28 + 14 * n
        if site == "Qornet ed-Deir":
            ax.scatter(lon, lat, s=size + 40, marker="*", c="#d97706", edgecolors="#78350f", linewidths=0.9, zorder=5)
        elif site in kin_sites:
            ax.scatter(lon, lat, s=size, c="#c0392b", alpha=0.90, edgecolors="#641e16", linewidths=0.9, zorder=4)
        else:
            ax.scatter(lon, lat, s=size, c="#2b6cb0", alpha=0.75, edgecolors="#1a365d", linewidths=0.6, zorder=3)

    ann_a = [
        ("İznik-Basilica\n(3-kin trio)", (29.72, 40.43), (20.5, 42.1)),
        ("Samantaş\n(1st-deg + distant)", (28.14, 37.34), (14.5, 39.2)),
        ("Qornet ed-Deir\n(NEW QED-2×QED-4)", (35.78, 34.08), (16.5, 32.2)),
        ("Ej-Jaouze\n(2 pairs)", (35.73, 33.90), (27.5, 30.8)),
        ("TellQarassa\n(syr005×syr013*)", (41.46, 36.83), (35.5, 41.2)),
        ("Sitifis, Algeria\n(n=3, 0 pairs)", (5.41, 36.19), (6.5, 38.6)),
    ]
    for txt, xy, xytext in ann_a:
        col = "#92400e" if "Qornet" in txt else ("#1a365d" if "Sitifis" in txt else "#7b241c")
        ec = "#d97706" if "Qornet" in txt else ("#2b6cb0" if "Sitifis" in txt else "#c0392b")
        ax.annotate(
            txt, xy=xy, xytext=xytext, fontsize=7.0,
            fontweight="bold" if col != "#1a365d" else "normal", color=col,
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=ec, alpha=0.92, lw=0.75),
            arrowprops=dict(arrowstyle="-", color=col, lw=0.7, shrinkA=0, shrinkB=3),
            zorder=6,
        )

    ax.scatter([], [], s=50, c="#c0392b", edgecolors="#641e16", label="Kin-bearing sites (4)")
    ax.scatter([], [], s=85, marker="*", c="#d97706", edgecolors="#78350f", label="Qornet ed-Deir (+QED-4)")
    ax.scatter([], [], s=50, c="#2b6cb0", edgecolors="#1a365d", label="Other sites (18*)")
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.9)

    ax.set_xlim(2.5, 46.5)
    ax.set_ylim(29.8, 43.8)
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    ax.set_title("A. Anatolia, Levant & North Africa (82 Burials)")
    ax.grid(alpha=0.2, linestyle="--")

    # --- Panel B: Adaptive Screen (z vs z_tv, main fit) ---
    ax = axes[1]
    ax.axvline(4.43, color="#718096", linestyle="--", lw=0.9, zorder=1)
    ax.axhline(2.0, color="#718096", linestyle="--", lw=0.9, zorder=1)

    fo_map = {(r["a"], r["b"]): r for r in fo_leads}
    plotted = set()
    for r in main_leads:
        if r["pair_role"] not in ("focal", "focal_med_anchor") or r["z"] == "NA":
            continue
        pk = (r["a"], r["b"])
        plotted.add(pk)
        z, zt = float(r["z"]), float(r["z_tv"])
        trig = r["trigger"] == "1"
        rec = r["recorded"] != "-"
        repro = (r["joint"] == "1" and r["priority_votes_fwd"] != "NA" and int(r["priority_votes_fwd"]) >= 11)
        if r["pair_role"] == "focal_med_anchor":
            ax.scatter(z, zt, s=56, marker="P", c="#0d9488", edgecolors="#115e59", linewidths=0.8, zorder=5)
        elif trig and rec and repro:
            ax.scatter(z, zt, s=52, c="#1e8449", edgecolors="#145a32", linewidths=0.8, zorder=5)
        elif trig and rec and not repro:
            ax.scatter(z, zt, s=54, marker="s", c="#d68910", edgecolors="#7e5109", linewidths=0.8, zorder=5)
        elif trig and not rec:
            ax.scatter(z, zt, s=66, marker="^", c="#8e44ad", edgecolors="#4a235a", linewidths=0.9, zorder=6)
        elif not trig and rec:
            ax.scatter(z, zt, s=60, marker="D", c="#2980b9", edgecolors="#154360", linewidths=0.9, zorder=5)

    for r in distant:
        pk = (r["a"], r["b"])
        if pk in plotted:
            continue
        z, zt = float(r["z"]), float(r["z_tv"])
        if pk == ("QED-2", "QED-4"):
            ax.scatter(z, zt, s=115, marker="*", c="#d97706", edgecolors="#78350f", linewidths=0.9, zorder=6)
        else:
            ax.scatter(z, zt, s=44, marker="o", c="#e74c3c", edgecolors="#78281f", linewidths=0.8, zorder=4)

    ann_b = [
        ("QED-2×QED-4 [NEW]\n38.2 cM 4-way, 6/6 sub", (3.32, 2.17), (14.5, 1.5)),
        ("R12229×R12233\n(ctrl r=0.956; 34.1 cM)", (6.12, 4.35), (17.5, 5.8)),
        ("syr005×syr013*\n(20/20 focal_only; Arabian bg)", (8.03, 6.33), (17.0, 10.6)),
        ("QED-2×QED-7\n(med_anchor ctrl)", (18.29, 15.17), (20.5, 15.8)),
        ("I20264×I20265 & I8366×I8367\n(1st-deg controls)", (27.54, 21.39), (21.0, 26.2)),
    ]
    for txt, xy, xytext in ann_b:
        ax.annotate(
            txt, xy=xy, xytext=xytext, fontsize=7.0,
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#cbd5e0", lw=0.7, alpha=0.92),
            arrowprops=dict(arrowstyle="-", color="#4a5568", lw=0.7),
            zorder=7,
        )

    ax.scatter([], [], s=44, c="#1e8449", edgecolors="#145a32", label="Exported ctrl links (3)")
    ax.scatter([], [], s=46, marker="s", c="#d68910", edgecolors="#7e5109", label="Main joint=0 ctrls (2)")
    ax.scatter([], [], s=48, marker="D", c="#2980b9", edgecolors="#154360", label="Sub-thresh ctrl (R12229×R12233)")
    ax.scatter([], [], s=48, marker="P", c="#0d9488", edgecolors="#115e59", label="med_anchor ctrl (QED-2×QED-7)")
    ax.scatter([], [], s=52, marker="^", c="#8e44ad", edgecolors="#4a235a", label="TellQarassa trigger (syr005×013)")
    ax.scatter([], [], s=85, marker="*", c="#d97706", edgecolors="#78350f", label="New Qornet ed-Deir (QED-2×4)")
    ax.scatter([], [], s=40, c="#e74c3c", edgecolors="#78281f", label="Samantaş distant noms (2)")
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.5)

    ax.set_xlim(0.0, 41.5)
    ax.set_ylim(-0.5, 31.8)
    ax.set_xlabel("All-marker adaptive Z (main fit)")
    ax.set_ylabel("Transversion adaptive Z (main fit)")
    ax.set_title("B. Adaptive Screen & Sensitivity")
    ax.grid(alpha=0.2, linestyle="--")

    # --- Panel C: Distant-kinship validation (4 audited pairs) ---
    ax = axes[2]
    drows = sorted(distant, key=lambda r: float(r["gk_all_llr"]))
    y_pos = np.arange(len(drows))
    h = 0.34
    all_llr = [float(r["gk_all_llr"]) for r in drows]
    tv_llr = [float(r["gk_tv_llr"]) for r in drows]
    ylabels = []
    for r in drows:
        tag = " [ctrl]" if (r["a"], r["b"]) == ("R12229", "R12233") else (" [NEW]" if (r["a"], r["b"]) == ("QED-2", "QED-4") else " [Sam.]")
        ylabels.append(f"{r['a']}×{r['b']}{tag}")

    ax.barh(y_pos + h / 2, all_llr, height=h, color="#2b6cb0", alpha=0.88, label="GK LLR (all markers)")
    ax.barh(y_pos - h / 2, tv_llr, height=h, color="#d97706", alpha=0.88, label="GK LLR (transversions)")

    for i, r in enumerate(drows):
        w4 = float(r["common_4way_longest_cm"])
        if w4 >= 12.0:
            note = f"4w:{w4:.1f}cM | 6/6 sub | LOCO {r['loco_all_same']}/{r['loco_tv_same']}"
        elif r["loco_all_same"] != "NA":
            note = f"4w:0cM | LOCO {r['loco_all_same']}/{r['loco_tv_same']}"
        else:
            note = f"4w:0cM | pm:{r['pm_all_c10_total12']}cM"
        ax.text(max(all_llr[i], tv_llr[i]) + 1.5, y_pos[i], note, va="center", fontsize=7.2, color="#1a202c")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(ylabels, fontsize=7.9)
    ax.set_xlim(0, 128)
    ax.set_xlabel("Genetic Kinship log-likelihood ratio (vs. unrelated)")
    ax.set_title("C. Distant-Kinship Validation (4 Audited Pairs)")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.2)
    ax.grid(axis="x", alpha=0.22, linestyle="--")

    fig.suptitle(
        "Phase 3 — Roman & Byzantine Anatolia, Levant & North Africa (79 focal + 3 med_anchor, 24 sites)",
        fontsize=11.1, fontweight="bold", y=0.96,
    )
    fig.text(
        0.5, 0.02,
        "*EphesosOctagonI.SG lacks archive lat/lon (scored in full). QED-2×QED-4 adds a 433–641 calCE relative to the Qornet ed-Deir chamber tomb (38.2 cM 4-way, 6/6 sub, 22/22 LOCO). "
        "Zero cross-site (>=10 km) pairs trigger across 22,118 scored pairs.",
        ha="center", fontsize=7.2, color="#4a5568",
    )

    for ext in ("png", "pdf"):
        out_p = FIG / f"roman_anatolia_summary.{ext}"
        fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print(f"Wrote {FIG / 'roman_anatolia_summary.png'} and .pdf")


if __name__ == "__main__":
    main()
