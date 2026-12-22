#!/usr/bin/env python3
"""Build publication summary figure for Phase 2 (04_eastern_mediterranean/balkans):
  Panel A: Map of 186 focal + 5 anchor Roman & Late Antique Balkans/Adriatic burials (50 sites)
           with kin-bearing localities and rejected pre-registered Croatian cross-site benchmarks.
  Panel B: Primary adaptive kinship screen (z vs z_tv) separating recorded controls, unannotated
           local discoveries (I33810×I33888, R6693×R6701), Steppe-outlier stratification traps
           (ASZK-1×Vim2b/R3545), and all 10 null pre-registered Croatian cross-settlement targets.
  Panel C: Multi-method validation (GK all/TV LLR & 4-way pHMM spans) contrasting the 5 positive
           distant/sub-threshold pairs against ASZK-1 stratification and pre-registered Croatian nulls.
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

    fig, axes = plt.subplots(1, 3, figsize=(16.6, 5.4), dpi=220, gridspec_kw={"width_ratios": [1.08, 1.04, 1.18]})
    fig.subplots_adjust(left=0.045, right=0.985, bottom=0.14, top=0.86, wspace=0.29)

    # --- Panel A: Geographic map of Balkans/Adriatic ---
    ax = axes[0]
    kin_sites = set()
    for cl in clusters:
        for s in cl["sites"].split(";"):
            kin_sites.add(s)

    site_pts = defaultdict(list)
    pdict = {r["master_id"]: r for r in people}
    for r in people:
        if r["group"] not in ("focal", "med_anchor", "jewish_anchor"):
            continue
        if r["lat"] in ("", "..", "NA") or r["lon"] in ("", "..", "NA"):
            continue
        site_pts[r["site"]].append((float(r["lon"]), float(r["lat"])))

    # Draw dashed lines for key rejected pre-registered cross-site Croatian benchmarks
    rej_lines = [
        ("R3544", "R3660"),    # Gardun x Scitarjevo 245 km
        ("I28388", "R3662"),   # Nustar x Sipar 417 km
        ("R3545", "R3663"),    # Gardun x Sipar 328 km
    ]
    for a, b in rej_lines:
        pa, pb = pdict[a], pdict[b]
        ax.plot([float(pa["lon"]), float(pb["lon"])], [float(pa["lat"]), float(pb["lat"])],
                linestyle=":", color="#94a3b8", lw=1.1, zorder=1)

    for site, pts in sorted(site_pts.items()):
        lon = float(np.mean([x[0] for x in pts]))
        lat = float(np.mean([x[1] for x in pts]))
        n = len(pts)
        size = 22 + 11 * n
        if site == "Sviloš-Kruševlje":
            ax.scatter(lon, lat, s=size + 35, marker="*", c="#d97706", edgecolors="#78350f", linewidths=0.9, zorder=5)
        elif site in kin_sites:
            ax.scatter(lon, lat, s=size, c="#c0392b", alpha=0.90, edgecolors="#641e16", linewidths=0.9, zorder=4)
        else:
            ax.scatter(lon, lat, s=size, c="#2b6cb0", alpha=0.72, edgecolors="#1a365d", linewidths=0.6, zorder=3)

    ann_a = [
        ("Hvar-Radošević\n(5-hub + 3 pairs)", (16.44, 43.17), (12.8, 39.8)),
        ("Trogir & Gardun\n(4-kin, cross-study)", (16.25, 43.52), (12.6, 41.85)),
        ("Nuštar\n(mother–son)", (18.84, 45.33), (20.1, 46.8)),
        ("Sviloš-Kruševlje\n(NEW 4th-deg: R6693×R6701)", (19.12, 45.80), (19.6, 48.2)),
        ("Viminacium sites\n(n=48, 0 pairs)", (21.22, 44.73), (21.6, 43.2)),
    ]
    for txt, xy, xytext in ann_a:
        col = "#92400e" if "Sviloš" in txt else ("#1a365d" if "Viminacium" in txt else "#7b241c")
        ec = "#d97706" if "Sviloš" in txt else ("#2b6cb0" if "Viminacium" in txt else "#c0392b")
        ax.annotate(
            txt, xy=xy, xytext=xytext, fontsize=7.1, fontweight="bold" if col != "#1a365d" else "normal",
            color=col,
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=ec, alpha=0.92, lw=0.75),
            arrowprops=dict(arrowstyle="-", color=col, lw=0.7, shrinkA=0, shrinkB=3),
            zorder=6,
        )
    ax.text(13.1, 47.4, "10/10 pre-reg Croatian\ncross-site targets: NULL", fontsize=7.1, color="#475569",
            bbox=dict(boxstyle="round,pad=0.22", fc="#f8fafc", ec="#94a3b8", lw=0.7))

    ax.scatter([], [], s=50, c="#c0392b", edgecolors="#641e16", label="Recorded kin locales (6)")
    ax.scatter([], [], s=80, marker="*", c="#d97706", edgecolors="#78350f", label="New 4th-deg site (Sviloš)")
    ax.scatter([], [], s=50, c="#2b6cb0", edgecolors="#1a365d", label="Other Balkan sites (44)")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.9)

    ax.set_xlim(12.2, 28.8)
    ax.set_ylim(37.2, 49.4)
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    ax.set_title("A. Balkans/Adriatic Corridor (191 Burials)")
    ax.grid(alpha=0.2, linestyle="--")

    # --- Panel B: Adaptive Kinship Screen (z vs z_tv) ---
    ax = axes[1]
    ax.axvline(4.43, color="#718096", linestyle="--", lw=0.9, zorder=1)
    ax.axhline(2.0, color="#718096", linestyle="--", lw=0.9, zorder=1)

    plotted = set()
    for r in leads:
        if r["pair_role"] not in ("focal", "focal_anchor") or r["z"] == "NA":
            continue
        pk = (r["a"], r["b"])
        plotted.add(pk)
        z, zt = float(r["z"]), float(r["z_tv"])
        trig = r["trigger"] == "1"
        rec = r["recorded"] != "-"
        pre = r["prereg_target"] == "1"
        repro = (r["joint"] == "1" and r["priority_votes_fwd"] != "NA" and int(r["priority_votes_fwd"]) >= 11)
        if pre:
            ax.scatter(z, zt, s=38, marker="x", c="#64748b", linewidths=1.1, zorder=3)
        elif r["pair_role"] == "focal_anchor" and rec:
            ax.scatter(z, zt, s=48, marker="P", c="#0d9488", edgecolors="#115e59", linewidths=0.7, zorder=4)
        elif r["pair_role"] == "focal_anchor" and not rec:
            ax.scatter(z, zt, s=56, marker="v", c="#9333ea", edgecolors="#581c87", linewidths=0.8, zorder=5)
        elif trig and rec and repro:
            ax.scatter(z, zt, s=46, c="#1e8449", edgecolors="#145a32", linewidths=0.7, zorder=4)
        elif trig and rec and not repro:
            ax.scatter(z, zt, s=52, marker="s", c="#d68910", edgecolors="#7e5109", linewidths=0.8, zorder=4)
        elif not trig and rec:
            ax.scatter(z, zt, s=56, marker="D", c="#2980b9", edgecolors="#154360", linewidths=0.8, zorder=5)

    for r in distant:
        pk = (r["a"], r["b"])
        if pk in plotted:
            continue
        z, zt = float(r["z"]), float(r["z_tv"])
        if pk == ("R6693", "R6701"):
            ax.scatter(z, zt, s=110, marker="*", c="#d97706", edgecolors="#78350f", linewidths=0.9, zorder=6)
        elif pk == ("I33810", "I33888"):
            ax.scatter(z, zt, s=62, marker="o", c="#e74c3c", edgecolors="#78281f", linewidths=0.9, zorder=6)
        else:
            ax.scatter(z, zt, s=30, marker="+", c="#94a3b8", linewidths=1.0, zorder=2)

    ann_b = [
        ("10/10 pre-reg\nCroatian nulls", (0.4, 0.5), (14.5, -1.5)),
        ("R6693×R6701 [NEW]\n3-chr 80.9cM 4-way", (3.71, 2.38), (18.5, 2.5)),
        ("I33810×I33888 [NEW]\nHvar closure", (6.53, 5.83), (22.0, 7.0)),
        ("ASZK-1×Vim2b/R3545\n(Steppe bg; 0cM 4-way)", (6.92, 5.87), (22.0, 11.8)),
        ("I26894×R3543\n(cross-study ctrl)", (9.66, 8.13), (24.5, 17.0)),
        ("1st-deg controls\n(Hvar, Trogir, Nuštar)", (36.5, 29.8), (13.0, 23.5)),
    ]
    for txt, xy, xytext in ann_b:
        ax.annotate(
            txt, xy=xy, xytext=xytext, fontsize=7.0,
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#cbd5e0", lw=0.7, alpha=0.92),
            arrowprops=dict(arrowstyle="-", color="#4a5568", lw=0.7),
            zorder=7,
        )

    ax.scatter([], [], s=40, c="#1e8449", edgecolors="#145a32", label="Exported ctrl links (12)")
    ax.scatter([], [], s=44, marker="s", c="#d68910", edgecolors="#7e5109", label="Low-ov ctrl (I34290×I35082)")
    ax.scatter([], [], s=46, marker="D", c="#2980b9", edgecolors="#154360", label="Sub-thresh ctrls (3, recov.)")
    ax.scatter([], [], s=80, marker="*", c="#d97706", edgecolors="#78350f", label="New 4th-deg (R6693×R6701)")
    ax.scatter([], [], s=44, c="#e74c3c", edgecolors="#78281f", label="New Hvar edge (I33810×I33888)")
    ax.scatter([], [], s=46, marker="v", c="#9333ea", edgecolors="#581c87", label="ASZK-1 Steppe bg (2)")
    ax.scatter([], [], s=34, marker="x", c="#64748b", label="Pre-reg Croatian nulls (10)")
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.6)

    ax.set_xlim(-2.5, 43.0)
    ax.set_ylim(-2.8, 37.5)
    ax.set_xlabel("All-marker adaptive Z (main fit)")
    ax.set_ylabel("Transversion adaptive Z (main fit)")
    ax.set_title("B. Adaptive Screen & Forensic Separation")
    ax.grid(alpha=0.2, linestyle="--")

    # --- Panel C: Multi-method resolution of positive distant vs Steppe bg vs pre-reg nulls ---
    ax = axes[2]
    dmap = {(r["a"], r["b"]): r for r in distant}
    show_keys = [
        ("I15743", "I15744", "I15743×I15744 [Trogir ctrl]"),
        ("I33810", "I33888", "I33810×I33888 [Hvar NEW]"),
        ("I33885", "I33888", "I33885×I33888 [Hvar ctrl]"),
        ("I15463", "I15743", "I15463×I15743 [Trogir ctrl]"),
        ("R6693", "R6701", "R6693×R6701 [Sviloš NEW]"),
        ("ASZK-1", "Vim2b", "ASZK-1×Vim2b [Steppe bg]"),
        ("R3544", "R3660", "R3544×R3660 [245km null]"),
        ("I26747", "I35081", "I26747×I35081 [23km null]"),
        ("I26745", "I28390", "I26745×I28390 [45km null]"),
    ]
    show_keys = list(reversed(show_keys))
    y_pos = np.arange(len(show_keys))
    h = 0.36
    all_llr = [float(dmap[(a, b)]["gk_all_llr"]) for a, b, _ in show_keys]
    tv_llr = [float(dmap[(a, b)]["gk_tv_llr"]) for a, b, _ in show_keys]
    ylabels = [lbl for _, _, lbl in show_keys]

    ax.barh(y_pos + h / 2, all_llr, height=h, color="#2b6cb0", alpha=0.88, label="GK LLR (all markers)")
    ax.barh(y_pos - h / 2, tv_llr, height=h, color="#d97706", alpha=0.88, label="GK LLR (transversions)")

    for i, (a, b, _) in enumerate(show_keys):
        r = dmap[(a, b)]
        w4 = float(r["common_4way_longest_cm"])
        if (a, b) == ("R6693", "R6701"):
            note = f"4w:{w4:.1f}cM (3 chr) | 6/6 sub"
        elif w4 >= 12.0:
            note = f"4w:{w4:.1f}cM | LOCO {r['loco_all_same']}/{r['loco_tv_same']}"
        elif float(r["gk_all_llr"]) == 0.0:
            note = "4w:0cM | GK unrelated (0.0)"
        elif a == "ASZK-1":
            note = "4w:0cM | Hun-oEastAsia bg"
        else:
            note = f"pm:{r['pm_all_c10_total12']}cM | LOCO {r['loco_all_same']}/{r['loco_tv_same']}"
        ax.text(max(all_llr[i], tv_llr[i]) + 1.4, y_pos[i], note, va="center", fontsize=6.9, color="#1a202c")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(ylabels, fontsize=7.4)
    ax.set_xlim(0, 128)
    ax.set_xlabel("Genetic Kinship log-likelihood ratio (vs. unrelated)")
    ax.set_title("C. Distant Discoveries vs. Pre-Reg Nulls")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.0)
    ax.grid(axis="x", alpha=0.22, linestyle="--")

    fig.suptitle(
        "Phase 2 — Roman & Late Antique Balkans/Adriatic (186 focal + 5 anchors, 50 sites) & Croatian Benchmark Audit",
        fontsize=11.1, fontweight="bold", y=0.96,
    )
    fig.text(
        0.5, 0.02,
        "Anchors scored in full and preserved in existing panels: med_anchor (I26709.AG, I26753.AG) & jewish_anchor (I33809.TW, I33893.TW, ASZK-1.SG). "
        "Zero cross-site (>=10 km) pairs pass 4-way pHMM; Sviloš-Kruševlje R6693×R6701 replicates across 3 autosomes (80.9 cM total).",
        ha="center", fontsize=7.3, color="#4a5568",
    )

    for ext in ("png", "pdf"):
        out_p = FIG / f"roman_balkans_summary.{ext}"
        fig.savefig(out_p, dpi=220)
    plt.close(fig)
    print(f"Wrote {FIG / 'roman_balkans_summary.png'} and .pdf")


if __name__ == "__main__":
    main()
