#!/usr/bin/env python3
"""Build publication summary figure for Study 36 (36_punic_greek_med):
  Panel A: Map of 396 focal + 3 med_anchor + 23 roman_anchor Mediterranean burials (950-140 BCE),
           highlighting kin-bearing cemeteries, the three-publication Kerkouane family (Moots 2023 x
           Ringbauer 2025 x Akbari 2026), Smiljan 5-person Adriatic kindred, and Monteriggioni duplicate hold.
  Panel B: Adaptive screen (z vs z_tv, main fit) separating exported controls, sub-threshold/distant
           recoveries, the Monteriggioni duplicate hold (EV19 x EV7A), and the Algeria-Villaricos ancestry lead.
  Panel C: Multi-method distant-kinship validation (GK all/TV LLR, 4-way pHMM tracts, 6-class sub balance,
           and 22-chr LOCO) across the top unannotated within-site discoveries and the sole cross-site nomination.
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
    distant = rd("distant_leads.tsv")
    clusters = rd("clusters.tsv")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.4,
        "axes.titlesize": 9.9,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.7,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(1, 3, figsize=(17.0, 5.4), dpi=220, gridspec_kw={"width_ratios": [1.18, 1.0, 1.15]})
    fig.subplots_adjust(left=0.042, right=0.985, bottom=0.14, top=0.86, wspace=0.28)

    # --- Panel A: Mediterranean Map ---
    ax = axes[0]
    kin_sites = {s for cl in clusters for s in cl["sites"].split(";")}
    special_sites = {"Kerkouene", "Smiljan", "Değirmendere", "Akhziv", "Monteriggioni"}
    site_pts = defaultdict(list)
    for r in people:
        if r["group"] not in ("focal", "med_anchor", "roman_anchor"):
            continue
        if r["lat"] in ("", "..", "NA") or r["lon"] in ("", "..", "NA"):
            continue
        site_pts[r["site"]].append((float(r["lon"]), float(r["lat"])))

    for site, pts in sorted(site_pts.items()):
        lon = float(np.mean([x[0] for x in pts]))
        lat = float(np.mean([x[1] for x in pts]))
        n = len(pts)
        size = 20 + 6.5 * min(n, 28)
        if site == "Monteriggioni":
            ax.scatter(lon, lat, s=size + 25, marker="X", c="#7c3aed", edgecolors="#4c1d95", linewidths=0.9, zorder=6)
        elif site in ("Kerkouene", "Smiljan"):
            ax.scatter(lon, lat, s=size + 42, marker="*", c="#d97706", edgecolors="#78350f", linewidths=0.9, zorder=6)
        elif site in kin_sites:
            ax.scatter(lon, lat, s=size, c="#c0392b", alpha=0.88, edgecolors="#641e16", linewidths=0.8, zorder=4)
        else:
            ax.scatter(lon, lat, s=size, c="#2b6cb0", alpha=0.68, edgecolors="#1a365d", linewidths=0.5, zorder=3)

    ann_a = [
        ("Villaricos\n(4-kin)", (-1.78, 37.24), (-7.2, 33.8)),
        ("Tharros\n(3-kin)", (8.44, 39.87), (-4.5, 40.4)),
        ("Monteriggioni\n(EV19×EV7A hold)", (11.22, 43.39), (-3.8, 45.3)),
        ("Smiljan\n(NEW 5-kin)", (15.32, 44.56), (17.2, 42.8)),
        ("Kerkouane\n(NEW 3-pub 5-kin)", (11.10, 36.95), (1.8, 32.1)),
        ("Değirmendere\n(2×5-kin)", (28.14, 37.34), (19.5, 34.0)),
        ("Akhziv\n(3+2 kin)", (35.10, 33.05), (26.2, 31.1)),
    ]
    for txt, xy, xytext in ann_a:
        if "NEW" in txt:
            col, ec = "#92400e", "#d97706"
        elif "hold" in txt:
            col, ec = "#4c1d95", "#7c3aed"
        else:
            col, ec = "#7b241c", "#c0392b"
        ax.annotate(
            txt, xy=xy, xytext=xytext, fontsize=6.9,
            fontweight="bold" if ("NEW" in txt or "hold" in txt) else "normal", color=col,
            bbox=dict(boxstyle="round,pad=0.20", fc="white", ec=ec, alpha=0.92, lw=0.75),
            arrowprops=dict(arrowstyle="-", color=col, lw=0.68, shrinkA=0, shrinkB=3),
            zorder=7,
        )

    ax.scatter([], [], s=75, marker="*", c="#d97706", edgecolors="#78350f", label="Major new kindreds (Kerkouane, Smiljan)")
    ax.scatter([], [], s=48, marker="X", c="#7c3aed", edgecolors="#4c1d95", label="Duplicate hold (Monteriggioni)")
    ax.scatter([], [], s=42, c="#c0392b", edgecolors="#641e16", label="Other kin-bearing sites")
    ax.scatter([], [], s=40, c="#2b6cb0", edgecolors="#1a365d", label="Other sampled sites")
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.4)

    ax.set_xlim(-8.5, 39.5)
    ax.set_ylim(30.0, 47.6)
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    ax.set_title("A. Archaic & Classical Mediterranean (422 Core Burials)")
    ax.grid(alpha=0.2, linestyle="--")

    # --- Panel B: Adaptive Screen (z vs z_tv, main fit) ---
    ax = axes[1]
    ax.axvline(4.43, color="#718096", linestyle="--", lw=0.9, zorder=1)
    ax.axhline(2.0, color="#718096", linestyle="--", lw=0.9, zorder=1)

    plotted = set()
    for r in main_leads:
        if r["pair_role"] not in ("focal", "focal_med_anchor", "focal_roman_anchor") or r["z"] == "NA":
            continue
        pk = (r["a"], r["b"])
        plotted.add(pk)
        z, zt = float(r["z"]), float(r["z_tv"])
        trig = r["trigger"] == "1"
        rec = r["recorded"] != "-"
        repro = (r["joint"] == "1" and r["priority_votes_fwd"] != "NA" and int(r["priority_votes_fwd"]) >= 11)
        if r["pair_role"] == "focal_roman_anchor":
            ax.scatter(z, zt, s=56, marker="P", c="#0d9488", edgecolors="#115e59", linewidths=0.8, zorder=5)
        elif trig and rec and repro:
            ax.scatter(z, zt, s=46, c="#1e8449", edgecolors="#145a32", linewidths=0.7, zorder=5)
        elif trig and rec and not repro:
            ax.scatter(z, zt, s=48, marker="s", c="#d68910", edgecolors="#7e5109", linewidths=0.7, zorder=5)
        elif not trig and r["geography"] == "cross_site":
            ax.scatter(z, zt, s=60, marker="v", c="#64748b", edgecolors="#1e293b", linewidths=0.8, zorder=6)
        elif not trig and rec:
            ax.scatter(z, zt, s=50, marker="D", c="#2980b9", edgecolors="#154360", linewidths=0.8, zorder=5)

    for r in distant:
        pk = (r["a"], r["b"])
        if pk in plotted:
            continue
        z, zt = float(r["z"]), float(r["z_tv"])
        w4 = float(r["common_4way_longest_cm"])
        if w4 >= 12.0:
            ax.scatter(z, zt, s=66, marker="*", c="#d97706", edgecolors="#78350f", linewidths=0.75, zorder=6)
        else:
            ax.scatter(z, zt, s=30, c="#94a3b8", alpha=0.75, edgecolors="#475569", linewidths=0.5, zorder=4)

    ann_b = [
        ("I23995×I23996 [Smiljan]\n39.2 cM 4-way, 20/20 fo", (7.53, 5.65), (17.5, 0.7)),
        ("I24215×I24494 [Kerkouane]\n178 cM 4-way, 3-pub", (5.38, 3.70), (20.5, 5.9)),
        ("I12433×I18193 (824 km)\n0 cM 4-way, 0/6 sub (null)", (3.62, 2.41), (18.5, 11.4)),
        ("TAQ005×TAQ015\n(-200 BCE roman_anchor)", (37.33, 29.19), (18.5, 29.8)),
        ("1st-deg archive controls\n(Tarquinia, Değirmendere, ...)", (39.41, 29.41), (20.5, 22.8)),
    ]
    for txt, xy, xytext in ann_b:
        ax.annotate(
            txt, xy=xy, xytext=xytext, fontsize=6.8,
            bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#cbd5e0", lw=0.7, alpha=0.92),
            arrowprops=dict(arrowstyle="-", color="#4a5568", lw=0.68),
            zorder=7,
        )

    ax.scatter([], [], s=42, c="#1e8449", edgecolors="#145a32", label="Reproducible ctrls (29)")
    ax.scatter([], [], s=44, marker="s", c="#d68910", edgecolors="#7e5109", label="Main joint=0 ctrls (5)")
    ax.scatter([], [], s=44, marker="P", c="#0d9488", edgecolors="#115e59", label="roman_anchor ctrls (2)")
    ax.scatter([], [], s=62, marker="*", c="#d97706", edgecolors="#78350f", label="4-way >=12 cM distant (14)")
    ax.scatter([], [], s=46, marker="v", c="#64748b", edgecolors="#1e293b", label="Cross-site null (824 km)")
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.4)

    ax.set_xlim(0.0, 46.5)
    ax.set_ylim(-0.5, 36.8)
    ax.set_xlabel("All-marker adaptive Z (main fit)")
    ax.set_ylabel("Transversion adaptive Z (main fit)")
    ax.set_title("B. Adaptive Screen (105,866 Scored Pairs)")
    ax.grid(alpha=0.2, linestyle="--")

    # --- Panel C: Top Unannotated Distant-Kinship Recoveries vs Cross-Site Null ---
    ax = axes[2]
    featured_keys = [
        ("I24215", "I24494", "Kerkouane [3-pub]"),
        ("I23904", "I23995", "Smiljan [NEW]"),
        ("I23995", "I23996", "Smiljan [NEW]"),
        ("I11788", "I11794", "Akhziv [NEW]"),
        ("I24215", "R11780", "Kerkouane [3-pub]"),
        ("I24193", "I24215", "Kerkouane [3-pub]"),
        ("I20224", "I20232", "Değirmendere [NEW]"),
        ("I23911", "I24639", "Smiljan [NEW]"),
        ("I3758", "I3759", "La Hoya [x-pub]"),
        ("I12433", "I18193", "Algeria×Spain [null]"),
    ]
    dmap = {(r["a"], r["b"]): r for r in distant}
    sub_bal = defaultdict(int)
    for r in rd("distant_substitutions.tsv"):
        if r["region"] == "common_4way" and r["both_alleles"] == "1":
            sub_bal[(r["a"], r["b"])] += 1

    rows_c = []
    for a, b, tag in reversed(featured_keys):
        if (a, b) in dmap:
            rows_c.append((a, b, tag, dmap[(a, b)]))

    y_pos = np.arange(len(rows_c))
    h = 0.36
    all_llr = [float(r["gk_all_llr"]) for _, _, _, r in rows_c]
    tv_llr = [float(r["gk_tv_llr"]) for _, _, _, r in rows_c]
    ylabels = [f"{a}×{b}\n{tag}" for a, b, tag, _ in rows_c]

    ax.barh(y_pos + h / 2, all_llr, height=h, color="#2b6cb0", alpha=0.88, label="GK LLR (all markers)")
    ax.barh(y_pos - h / 2, tv_llr, height=h, color="#d97706", alpha=0.88, label="GK LLR (transversions)")

    for i, (a, b, tag, r) in enumerate(rows_c):
        w4 = float(r["common_4way_longest_cm"])
        if w4 >= 12.0:
            sb = sub_bal[(a, b)]
            note = f"4w:{w4:.1f}cM | {sb}/6 sub | LOCO {r['loco_all_same']}/{r['loco_tv_same']}"
        else:
            note = "4w:0cM | 0/6 sub (ancestry)"
        ax.text(max(all_llr[i], tv_llr[i]) + 2.0, y_pos[i], note, va="center", fontsize=6.7, color="#1a202c")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(ylabels, fontsize=6.8)
    ax.set_xlim(0, 205)
    ax.set_xlabel("Genetic Kinship log-likelihood ratio (vs. unrelated)")
    ax.set_title("C. Unannotated Distant Kin vs. Cross-Site Null")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.9)
    ax.grid(axis="x", alpha=0.22, linestyle="--")

    fig.suptitle(
        "Study 36 — Phoenician, Punic, Greek & Etruscan Maritime Mediterranean (396 focal + 26 anchors, 950–140 BCE)",
        fontsize=11.0, fontweight="bold", y=0.96,
    )
    fig.text(
        0.5, 0.02,
        "Identity guard places Etruscan Monteriggioni EV19.SG×EV7A.SG (22-chr median 0.505, 20/22 <=0.65) on hold. "
        "Zero cross-site (>=10 km) pairs pass 4-way pHMM; within-site review stitches three studies at Punic Kerkouane and recovers a 5-person Adriatic kindred at Smiljan.",
        ha="center", fontsize=7.1, color="#4a5568",
    )

    for ext in ("png", "pdf"):
        out_p = FIG / f"punic_greek_med_summary.{ext}"
        fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print(f"Wrote {FIG / 'punic_greek_med_summary.png'} and .pdf")


if __name__ == "__main__":
    main()
