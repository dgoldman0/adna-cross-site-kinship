#!/usr/bin/env python3
"""Build publication summary figure for Study 41 (41_aegean_anatolia_ba):
  Panel A: Map of 276 Bronze Age Eastern Mediterranean core burials (203 focal + 72 med_anchor +
           1 punic_anchor, 3000-901 BCE), highlighting cross-publication kindreds (Lasithi,
           Palace of Nestor, Oylum Höyük, Atchana-Alalakh, Baq'ah) and unannotated discoveries
           (Mygdalia two-sided bridge, Koukounaries, Harmanören-Göndürle-Höyük).
  Panel B: Adaptive screen (z vs z_tv, main fit) separating reproducible controls, unannotated
           focal triggers, med_anchor links, and 4-way distant recoveries.
  Panel C: Multi-method distant-kinship validation (GK all/TV LLR, 4-way pHMM tracts, 6-class
           substitution balance, and 22-chr LOCO) across top unannotated distant discoveries.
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

    fig, axes = plt.subplots(1, 3, figsize=(17.2, 5.5), dpi=220, gridspec_kw={"width_ratios": [1.18, 1.0, 1.18]})
    fig.subplots_adjust(left=0.042, right=0.985, bottom=0.14, top=0.86, wspace=0.28)

    # --- Panel A: Eastern Mediterranean Map ---
    ax = axes[0]
    kin_sites = {s for cl in clusters for s in cl["sites"].split(";")}
    featured_sites = {"Lasithi", "Mygdalia", "Harmanören-Göndürle-Höyük", "Koukounaries", "Oylum Höyük"}
    site_pts = defaultdict(list)
    for r in people:
        if r["group"] not in ("focal", "med_anchor", "punic_anchor"):
            continue
        if r["lat"] in ("", "..", "NA") or r["lon"] in ("", "..", "NA"):
            continue
        site_pts[r["site"]].append((float(r["lon"]), float(r["lat"])))

    for site, pts in sorted(site_pts.items()):
        lon = float(np.mean([x[0] for x in pts]))
        lat = float(np.mean([x[1] for x in pts]))
        n = len(pts)
        size = 20 + 6.5 * min(n, 28)
        if site in featured_sites:
            ax.scatter(lon, lat, s=size + 42, marker="*", c="#d97706", edgecolors="#78350f", linewidths=0.9, zorder=6)
        elif site in kin_sites:
            ax.scatter(lon, lat, s=size, c="#c0392b", alpha=0.88, edgecolors="#641e16", linewidths=0.8, zorder=4)
        else:
            ax.scatter(lon, lat, s=size, c="#2b6cb0", alpha=0.68, edgecolors="#1a365d", linewidths=0.5, zorder=3)

    ann_a = [
        ("Mygdalia\n(MYG005 2-sided)", (21.78, 38.19), (19.6, 40.3)),
        ("Palace of Nestor\n(x-pub 3-kin)", (21.69, 37.03), (19.4, 34.8)),
        ("Koukounaries\n(NEW 2-kin)", (25.21, 37.13), (24.0, 39.6)),
        ("Lasithi\n(3-pub 15-kin)", (25.44, 35.18), (22.3, 32.3)),
        ("Harmanören\n(NEW 2-kin)", (30.71, 37.92), (28.7, 40.1)),
        ("Oylum Höyük\n(x-pub 3-kin)", (37.17, 36.69), (35.8, 39.8)),
        ("Atchana-Alalakh\n(x-pub 2+2 kin)", (36.38, 36.24), (37.8, 34.4)),
        ("Tatika\n(3-kin 4-way)", (41.87, 37.54), (39.5, 39.0)),
        ("Baq'ah & Megiddo\n(med_anchor seam)", (35.38, 32.35), (29.8, 31.1)),
    ]
    for txt, xy, xytext in ann_a:
        is_hi = ("NEW" in txt or "2-sided" in txt or "15-kin" in txt)
        col, ec = ("#92400e", "#d97706") if is_hi else ("#7b241c", "#c0392b")
        ax.annotate(
            txt, xy=xy, xytext=xytext, fontsize=6.6,
            fontweight="bold" if is_hi else "normal", color=col,
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=ec, alpha=0.92, lw=0.72),
            arrowprops=dict(arrowstyle="-", color=col, lw=0.65, shrinkA=0, shrinkB=3),
            zorder=7,
        )

    ax.scatter([], [], s=72, marker="*", c="#d97706", edgecolors="#78350f", label="Headline discoveries / 3-pub kindreds")
    ax.scatter([], [], s=42, c="#c0392b", edgecolors="#641e16", label="Other kin-bearing sites")
    ax.scatter([], [], s=40, c="#2b6cb0", edgecolors="#1a365d", label="Other sampled sites")
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.3)

    ax.set_xlim(18.8, 43.8)
    ax.set_ylim(30.4, 41.8)
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    ax.set_title("A. Bronze Age Aegean, Anatolia & Levant (276 Core)")
    ax.grid(alpha=0.2, linestyle="--")

    # --- Panel B: Adaptive Screen (z vs z_tv, main fit) ---
    ax = axes[1]
    ax.axvline(4.43, color="#718096", linestyle="--", lw=0.9, zorder=1)
    ax.axhline(2.0, color="#718096", linestyle="--", lw=0.9, zorder=1)

    plotted = set()
    for r in main_leads:
        if r["pair_role"] not in ("focal", "focal_med_anchor", "focal_punic_anchor") or r["z"] == "NA":
            continue
        pk = (r["a"], r["b"])
        plotted.add(pk)
        z, zt = float(r["z"]), float(r["z_tv"])
        trig = r["trigger"] == "1"
        rec = r["recorded"] != "-"
        repro = (r["joint"] == "1" and r["priority_votes_fwd"] != "NA" and int(r["priority_votes_fwd"]) >= 11)
        if r["pair_role"] == "focal_med_anchor":
            ax.scatter(z, zt, s=46, marker="P", c="#0d9488", edgecolors="#115e59", linewidths=0.75, zorder=5)
        elif trig and not rec:
            ax.scatter(z, zt, s=66, marker="*", c="#d97706", edgecolors="#78350f", linewidths=0.8, zorder=6)
        elif trig and rec and repro:
            ax.scatter(z, zt, s=44, c="#1e8449", edgecolors="#145a32", linewidths=0.7, zorder=5)
        elif trig and rec and not repro:
            ax.scatter(z, zt, s=46, marker="s", c="#ca8a04", edgecolors="#713f12", linewidths=0.7, zorder=5)
        elif not trig and rec:
            ax.scatter(z, zt, s=48, marker="D", c="#2980b9", edgecolors="#154360", linewidths=0.75, zorder=5)

    for r in distant:
        pk = (r["a"], r["b"])
        if pk in plotted:
            continue
        z, zt = float(r["z"]), float(r["z_tv"])
        w4 = float(r["common_4way_longest_cm"])
        if w4 >= 12.0:
            ax.scatter(z, zt, s=56, marker="^", c="#e11d48", edgecolors="#881337", linewidths=0.7, zorder=6)
        else:
            ax.scatter(z, zt, s=26, c="#94a3b8", alpha=0.7, edgecolors="#475569", linewidths=0.45, zorder=4)

    ann_b = [
        ("5 unannotated focal triggers\n(MYG004/003×005, KUK, I2495, HGC033)", (11.61, 8.81), (15.5, 4.0)),
        ("4-way distant recoveries\n(Lasithi 3-pub, Baq'ah, Tatika)", (4.74, 5.02), (16.5, 10.5)),
        ("Oylum Höyük x-pub\n(I14782/84/89, 20/20)", (36.21, 28.73), (17.5, 29.8)),
        ("Atchana x-pub\n(ALA011×ALA123)", (32.69, 24.06), (17.5, 22.8)),
    ]
    for txt, xy, xytext in ann_b:
        ax.annotate(
            txt, xy=xy, xytext=xytext, fontsize=6.6,
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#cbd5e0", lw=0.7, alpha=0.92),
            arrowprops=dict(arrowstyle="-", color="#4a5568", lw=0.65),
            zorder=7,
        )

    ax.scatter([], [], s=62, marker="*", c="#d97706", edgecolors="#78350f", label="Unannotated focal triggers (5)")
    ax.scatter([], [], s=42, c="#1e8449", edgecolors="#145a32", label="Reproducible focal ctrls (26)")
    ax.scatter([], [], s=44, marker="P", c="#0d9488", edgecolors="#115e59", label="med_anchor Levant pairs")
    ax.scatter([], [], s=52, marker="^", c="#e11d48", edgecolors="#881337", label="4-way >=12 cM distant (18)")
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.3)

    ax.set_xlim(-1.0, 42.0)
    ax.set_ylim(-1.2, 34.0)
    ax.set_xlabel("All-marker adaptive Z (main fit)")
    ax.set_ylabel("Transversion adaptive Z (main fit)")
    ax.set_title("B. Adaptive Screen (49,556 Scored Pairs)")
    ax.grid(alpha=0.2, linestyle="--")

    # --- Panel C: Top Unannotated Distant-Kinship Recoveries ---
    ax = axes[2]
    featured_keys = [
        ("HGC011", "HGC018", "Lasithi [HGC]"),
        ("HGC001", "HGC017-023-029", "Lasithi [HGC]"),
        ("I3987", "I6460", "Baq'ah [x-pub]"),
        ("HGC024", "I0070", "Lasithi [x-pub]"),
        ("HGC011", "I0073", "Lasithi [x-pub]"),
        ("HGC006-035", "HGC017-023-029", "Lasithi [HGC]"),
        ("HGC011", "HGC017-023-029", "Lasithi [HGC]"),
        ("I4478", "I4619", "Tatika [ctrl]"),
        ("HGC033", "I0071", "Lasithi [x-pub]"),
        ("HGC017-023-029", "I0070", "Lasithi [x-pub]"),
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
    short = lambda s: s.replace("HGC017-023-029", "HGC017*").replace("HGC006-035", "HGC006*")
    ylabels = [f"{short(a)}×{short(b)}\n{tag}" for a, b, tag, _ in rows_c]

    ax.barh(y_pos + h / 2, all_llr, height=h, color="#2b6cb0", alpha=0.88, label="GK LLR (all markers)")
    ax.barh(y_pos - h / 2, tv_llr, height=h, color="#d97706", alpha=0.88, label="GK LLR (transversions)")

    for i, (a, b, tag, r) in enumerate(rows_c):
        w4 = float(r["common_4way_longest_cm"])
        sb = sub_bal[(a, b)]
        note = f"4w:{w4:.1f}cM | {sb}/6 sub | LOCO {r['loco_all_same']}/{r['loco_tv_same']}"
        ax.text(max(all_llr[i], tv_llr[i]) + 2.5, y_pos[i], note, va="center", fontsize=6.5, color="#1a202c")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(ylabels, fontsize=6.6)
    ax.set_xlim(0, 265)
    ax.set_xlabel("Genetic Kinship log-likelihood ratio (vs. unrelated)")
    ax.set_title("C. Distant-Kinship 4-Way Recoveries (Top 10)")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.8)
    ax.grid(axis="x", alpha=0.22, linestyle="--")

    fig.suptitle(
        "Study 41 — Bronze Age Aegean, Anatolia & Eastern Mediterranean (203 focal + 73 anchors, 3000–901 BCE)",
        fontsize=11.0, fontweight="bold", y=0.96,
    )
    fig.text(
        0.5, 0.02,
        "Zero duplicate holds and zero cross-site (>=10 km) hits across 49,556 pairs (0/6 relaxed cross-site probe). "
        "Within-site review exports 5 unannotated focal links (Mygdalia two-sided bridge MYG005, Koukounaries, Harmanören, Lasithi) and stitches 3 publications at Lasithi.",
        ha="center", fontsize=7.0, color="#4a5568",
    )

    for ext in ("png", "pdf"):
        out_p = FIG / f"aegean_anatolia_ba_summary.{ext}"
        fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print(f"Wrote {FIG / 'aegean_anatolia_ba_summary.png'} and .pdf")


if __name__ == "__main__":
    main()
