#!/usr/bin/env python3
"""Build publication summary figure for Study 44 (44_medieval_mediterranean):
  Panel A: Map of 170 focal High and Late Medieval Mediterranean burials (1001-1850 CE) and
           118 read-only seam anchors across 13 countries, highlighting reproducible kindreds
           (São Miguel de Odrinhas, Torre Velha, Barç 4-kin, Çapalıbağ, Stratonikeia, Betxí,
           Oylum Höyük 1000 CE seam, Tilbeşar, Tell el-Hesi) and rejected ancestry-structure pairs.
  Panel B: Adaptive Kinship screen (z vs z_tv, main fit) separating 8/8 focal controls,
           1/1 cross-boundary seam control, 3 unannotated Portuguese 12 cM discoveries,
           4-person Barç cluster, and rejected asymmetric ancestry pairs.
  Panel C: Distant-kinship multi-method audit (GK all/TV LLR, 4-way pHMM, and 22-chr LOCO)
           contrasting validated Barç/Stratonikeia leads against rejected Kalehöyük/Odrinhas pairs.
"""
from __future__ import annotations

from collections import defaultdict
import csv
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
        "axes.titlesize": 9.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(1, 3, figsize=(18.4, 5.6), dpi=220, gridspec_kw={"width_ratios": [1.26, 1.0, 1.12]})
    fig.subplots_adjust(left=0.038, right=0.985, bottom=0.14, top=0.85, wspace=0.39)

    # --- Panel A: Mediterranean Map ---
    ax = axes[0]
    featured_sites = {"São Miguel de Odrinhas", "Torre Velha", "Barç", "Stratonikeia-West-Church", "Oylum Höyük"}
    kin_sites = {
        "Tell el-Hesi", "Palau Castell de Betxí", "Tilbeşar Höyük",
        "Stratonikeia-and-Lagina", "Çapalıbağ",
    }
    focal_pts = defaultdict(list)
    seam_pts = defaultdict(list)
    for r in people:
        if r["lat"] in ("", "..", "NA") or r["lon"] in ("", "..", "NA"):
            continue
        pt = (float(r["lon"]), float(r["lat"]))
        if r["group"] == "focal":
            focal_pts[r["site"]].append(pt)
        elif r["group"] == "seam_anchor":
            seam_pts[r["site"]].append(pt)

    for site, pts in sorted(seam_pts.items()):
        lon, lat = float(np.mean([x[0] for x in pts])), float(np.mean([x[1] for x in pts]))
        ax.scatter(lon, lat, s=16, c="#cbd5e1", edgecolors="#94a3b8", linewidths=0.4, zorder=2)

    for site, pts in sorted(focal_pts.items()):
        lon, lat = float(np.mean([x[0] for x in pts])), float(np.mean([x[1] for x in pts]))
        n = len(pts)
        size = 24 + 7.0 * min(n, 16)
        if site in featured_sites:
            ax.scatter(lon, lat, s=size + 46, marker="*", c="#d97706", edgecolors="#78350f", linewidths=0.9, zorder=6)
        elif site in kin_sites:
            ax.scatter(lon, lat, s=size, c="#c0392b", alpha=0.88, edgecolors="#641e16", linewidths=0.8, zorder=4)
        else:
            ax.scatter(lon, lat, s=size, c="#2563eb", alpha=0.72, edgecolors="#1e3a8a", linewidths=0.5, zorder=3)

    # Dashed lines for rejected cross-site ancestry-structure traps
    def site_xy(name):
        pts = focal_pts.get(name) or seam_pts.get(name)
        return float(np.mean([x[0] for x in pts])), float(np.mean([x[1] for x in pts]))

    for s1, s2 in (("Nécropolis de Torna Alta", "Loulé - Quinta da Boavista"), ("Çapalıbağ", "Kalehöyük")):
        x1, y1 = site_xy(s1)
        x2, y2 = site_xy(s2)
        ax.plot([x1, x2], [y1, y2], ls="--", lw=1.1, color="#64748b", alpha=0.8, zorder=3)

    ann_a = [
        ("Odrinhas\n(3-kin, sep_1_3)", site_xy("São Miguel de Odrinhas"), (-9.6, 42.6), True),
        ("Torre Velha\n(1st-deg)", site_xy("Torre Velha"), (-10.2, 35.0), True),
        ("Betxí (2.5d)", site_xy("Palau Castell de Betxí"), (-1.0, 43.5), False),
        ("Barç\n(4-kin, 2-pub)", site_xy("Barç"), (16.5, 44.1), True),
        ("Stratonikeia &\nÇapalıbağ", site_xy("Çapalıbağ"), (20.2, 33.8), True),
        ("Oylum Höyük\n(1000 CE seam)", site_xy("Oylum Höyük"), (33.0, 42.9), True),
        ("Tilbeşar", site_xy("Tilbeşar Höyük"), (39.6, 39.2), False),
        ("Tell el-Hesi", site_xy("Tell el-Hesi"), (38.8, 30.8), False),
    ]
    for txt, xy, xytext, hi in ann_a:
        col, ec = ("#92400e", "#d97706") if hi else ("#7b241c", "#c0392b")
        ax.annotate(
            txt, xy=xy, xytext=xytext, fontsize=7.0, fontweight="bold" if hi else "normal",
            color=col, ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.22", fc="#fffbeb" if hi else "#fff5f5", ec=ec, lw=0.65, alpha=0.92),
            arrowprops=dict(arrowstyle="-", color=ec, lw=0.75, shrinkA=2, shrinkB=4),
            zorder=8,
        )
    ax.text(-4.8, 35.8, "asymmetric\n(rejected)", fontsize=6.6, color="#475569", ha="center", style="italic")
    ax.text(29.8, 39.1, "Turkic bg\n(rejected)", fontsize=6.6, color="#475569", ha="center", style="italic")

    ax.set_xlim(-17.0, 44.2)
    ax.set_ylim(29.8, 46.5)
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    ax.set_title("A. Medieval Mediterranean Cohort (170 focal, 1001–1850 CE)")
    ax.grid(True, ls=":", alpha=0.3)

    # Legend in bottom-left empty Atlantic/North Africa corner
    handles_a = [
        ax.scatter([], [], s=55, marker="*", c="#d97706", edgecolors="#78350f", label="Highlighted / unannotated kindred"),
        ax.scatter([], [], s=35, c="#c0392b", edgecolors="#641e16", label="Archive kin site"),
        ax.scatter([], [], s=32, c="#2563eb", edgecolors="#1e3a8a", label="Other focal site (1001–1850 CE)"),
        ax.scatter([], [], s=18, c="#cbd5e1", edgecolors="#94a3b8", label="Read-only seam anchor"),
    ]
    ax.legend(handles=handles_a, loc="lower left", fontsize=6.7, frameon=True, framealpha=0.92)

    # --- Panel B: Adaptive Screen z vs z_tv ---
    ax = axes[1]
    ax.axvline(4.43, ls="--", lw=0.9, color="#94a3b8")
    ax.axhline(2.0, ls="--", lw=0.9, color="#94a3b8")

    # Plot main_leads (focal & focal_x_seam) and distant_leads
    plotted = set()
    for r in main_leads:
        if r["pair_role"] not in ("focal", "focal_x_seam") or r["z"] == "NA":
            continue
        zv, ztv = float(r["z"]), float(r["z_tv"])
        pk = (r["a"], r["b"])
        plotted.add(pk)
        if r["pair_role"] == "focal_x_seam" and int(r["trigger"]) == 1:
            ax.scatter(zv, ztv, s=78, marker="D", c="#0d9488", edgecolors="#134e4a", lw=0.9, zorder=6)
        elif int(r["trigger"]) == 1 and int(r["joint"]) == 1 and r["recorded"] != "-":
            ax.scatter(zv, ztv, s=56, c="#c0392b", edgecolors="#641e16", lw=0.8, zorder=5)
        elif int(r["trigger"]) == 1 and int(r["joint"]) == 1 and r["recorded"] == "-":
            ax.scatter(zv, ztv, s=86, marker="*", c="#d97706", edgecolors="#78350f", lw=0.9, zorder=7)
        elif int(r["trigger"]) == 1 and r["original"] == "asymmetric":
            ax.scatter(zv, ztv, s=58, marker="x", c="#64748b", lw=1.6, zorder=5)
        elif int(r["trigger"]) == 1:
            ax.scatter(zv, ztv, s=62, marker="^", c="#ea580c", edgecolors="#7c2d12", lw=0.8, zorder=6)
        else:
            ax.scatter(zv, ztv, s=40, marker="x", c="#94a3b8", lw=1.2, zorder=4)

    for r in distant:
        pk = (r["a"], r["b"])
        if pk in plotted:
            continue
        zv, ztv = float(r["z"]), float(r["z_tv"])
        is_val = float(r["common_4way_longest_cm"]) >= 12.0 or (float(r["gk_all_llr"]) >= 15.0 and float(r["gk_tv_llr"]) >= 8.0)
        if is_val:
            ax.scatter(zv, ztv, s=56, marker="s", c="#7c3aed", edgecolors="#4c1d95", lw=0.8, zorder=6)
        else:
            ax.scatter(zv, ztv, s=30, c="#cbd5e1", edgecolors="#64748b", lw=0.6, zorder=3)

    ann_b = [
        ("I13835×I13837\n(Barç 1.0d)", (42.20, 36.07), (31.5, 35.5)),
        ("LP114_3×LP114_4\n& LP111_5×LP111_6", (35.75, 26.4), (24.5, 29.8)),
        ("I14790×I14791\n(Oylum seam)", (32.40, 23.72), (34.8, 16.5)),
        ("I20329×I20570", (16.72, 13.42), (23.0, 11.2)),
        ("LP114_3×LP114_5\n& Barç I13833", (8.9, 6.8), (18.5, 5.2)),
        ("I3810×LP115_5\n(asymmetric)", (6.33, 2.84), (17.0, 0.2)),
        ("Barç/Strat.\n4-way distant", (5.41, 3.98), (9.5, 16.8)),
    ]
    for txt, xy, xytext in ann_b:
        ax.annotate(
            txt, xy=xy, xytext=xytext, fontsize=6.7, color="#1e293b", ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#cbd5e1", lw=0.55, alpha=0.92),
            arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.65, shrinkA=2, shrinkB=4),
            zorder=8,
        )

    handles_b = [
        ax.scatter([], [], s=50, c="#c0392b", edgecolors="#641e16", label="Focal AADR control (8/8)"),
        ax.scatter([], [], s=65, marker="*", c="#d97706", edgecolors="#78350f", label="Portuguese 12 cM discovery (3)"),
        ax.scatter([], [], s=55, marker="D", c="#0d9488", edgecolors="#134e4a", label="1000 CE seam control (1/1)"),
        ax.scatter([], [], s=45, marker="^", c="#ea580c", edgecolors="#7c2d12", label="Barç genome/unstable (2)"),
        ax.scatter([], [], s=45, marker="s", c="#7c3aed", edgecolors="#4c1d95", label="Distant 4-way/GK lead (4)"),
        ax.scatter([], [], s=40, marker="x", c="#64748b", label="Rejected asymmetric / bg"),
    ]
    ax.legend(handles=handles_b, loc="upper left", fontsize=6.4, frameon=True, framealpha=0.92)
    ax.set_xlim(-1.0, 45.5)
    ax.set_ylim(-1.8, 39.5)
    ax.set_xlabel("Adaptive regional Z (all SNPs)")
    ax.set_ylabel("Adaptive regional Z (transversions)")
    ax.set_title("B. Adaptive Kinship Screen (main fit, n = 344)")
    ax.grid(True, ls=":", alpha=0.3)

    # --- Panel C: Distant-Kinship Multi-Method Audit ---
    ax = axes[2]
    show_order = [
        ("I13835", "I13836", "Barç I13835×I13836\n(2-pub, 44.3 cM 4-way)"),
        ("I13833", "I13836", "Barç I13833×I13836\n(15.1 cM 4-way)"),
        ("I20145", "I20147", "Stratonikeia I20145×I20147\n(22/22 LOCO)"),
        ("I13836", "I13837", "Barç I13836×I13837\n(22/22 LOCO)"),
        ("I14686", "I14687", "Bardhoc I14686×I14687\n(borderline)"),
        ("I20323", "MA2195", "I20323×MA2195\n(rejected, ratio>1)"),
        ("I20328", "MA2195", "I20328×MA2195\n(rejected, ratio>1)"),
        ("LP114_4", "LP114_5", "Odrinhas LP114_4×LP114_5\n(unrelated, sep_1_3)"),
    ]
    d_map = {(r["a"], r["b"]): r for r in distant}
    labels, all_llrs, tv_llrs, notes = [], [], [], []
    for a, b, lbl in show_order:
        r = d_map[(a, b)]
        labels.append(lbl)
        all_llrs.append(float(r["gk_all_llr"]))
        tv_llrs.append(float(r["gk_tv_llr"]))
        loco = f"LOCO {r['loco_all_same']}/{r['loco_tv_same']}" if r["loco_all_same"] != "NA" else ""
        notes.append(loco)

    y = np.arange(len(labels))
    h = 0.36
    ax.barh(y - h / 2, all_llrs, height=h, color="#2563eb", alpha=0.88, label="Genetic Kinship LLR (all SNPs)")
    ax.barh(y + h / 2, tv_llrs, height=h, color="#d97706", alpha=0.88, label="Genetic Kinship LLR (transversions)")
    ax.axvline(15.0, ls="--", lw=0.8, color="#2563eb", alpha=0.5)
    ax.axvline(8.0, ls=":", lw=0.8, color="#d97706", alpha=0.6)
    for idx, (la, lt, nt) in enumerate(zip(all_llrs, tv_llrs, notes)):
        mx = max(la, lt)
        if nt and idx < 4:
            ax.text(mx + 1.0, idx, nt, va="center", ha="left", fontsize=6.6, color="#334155")

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.2)
    ax.invert_yaxis()
    ax.set_xlim(0, 74)
    ax.set_xlabel("Pairwise log-likelihood ratio over unrelated (Genetic Kinship)")
    ax.set_title("C. Distant-Kinship Validation & Ancestry Exclusions")
    ax.legend(loc="lower right", fontsize=6.7, frameon=True, framealpha=0.92)
    ax.grid(True, axis="x", ls=":", alpha=0.3)

    fig.suptitle(
        "Study 44: High & Late Medieval Mediterranean Kinship Network (AADR v66.p1, 1001–1850 CE, n = 170 focal)",
        fontsize=11.4, fontweight="bold", y=0.96,
    )
    for ext in ("png", "pdf"):
        out_path = FIG / f"study44_medieval_mediterranean.{ext}"
        fig.savefig(out_path, dpi=220)
        print("Saved", out_path)


if __name__ == "__main__":
    main()
