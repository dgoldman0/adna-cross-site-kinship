#!/usr/bin/env python3
"""Build publication summary figure for Study 45 (45_medieval_nw_europe):
  Panel A: Map of 879 focal Medieval & Early Modern NW European burials (400-1850 CE) and
           124 read-only seam anchors across UK, Ireland, Belgium, Netherlands, France, and
           Germany, highlighting Sint-Truiden (11 cross-pub duplicate holds + ST0027xST2101),
           Oakington (2-pub I0769xOAI006), Cambridgeshire, Eastry, Ely, West Heslerton,
           Koksijde, and Metz/Moselle PRJEB53564 mtDNA sites.
  Panel B: Adaptive Kinship screen (z vs z_tv, main fit, n=1,003) separating 52/53 scorable
           focal controls, 15/15 seam controls, 7 unannotated focal 12 cM panel links,
           2-pub Oakington / admixed Eastry distant discoveries, and rejected asymmetric
           Norwich x Sint-Truiden triggers.
  Panel C: Distant-kinship multi-method audit (Genetic Kinship all/TV LLR, 4-way pHMM, and
           22-chr LOCO) contrasting validated unannotated focal kindreds against the rejected
           cross-site asymmetric lead (SB605 x ST2299).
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

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.3,
        "axes.titlesize": 9.6,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(1, 3, figsize=(18.6, 5.7), dpi=220, gridspec_kw={"width_ratios": [1.18, 1.0, 1.15]})
    fig.subplots_adjust(left=0.042, right=0.985, bottom=0.13, top=0.85, wspace=0.40)

    # --- Panel A: NW Europe Map ---
    ax = axes[0]
    featured_sites = {"Sint-Truiden Groenmarkt", "Trudoplein", "Oakington", "Cambridgeshire", "Eastry", "Ely"}
    kin_sites = {"West Heslerton", "Koksijde", "Lakenheath", "Sedgeford", "Hatherdene", "St John's College Oxford"}
    focal_pts = defaultdict(list)
    seam_pts = defaultdict(list)
    for r in people:
        if r["lat"] in ("", "..", "NA") or r["lon"] in ("", "..", "NA"):
            continue
        pt = (float(r["lon"]), float(r["lat"]))
        if r["group"] == "focal":
            focal_pts[r["site"]].append(pt)
        else:
            seam_pts[r["site"]].append(pt)

    for site, pts in sorted(seam_pts.items()):
        lon, lat = float(np.mean([x[0] for x in pts])), float(np.mean([x[1] for x in pts]))
        ax.scatter(lon, lat, s=16, c="#cbd5e1", edgecolors="#94a3b8", linewidths=0.45, zorder=2)

    for site, pts in sorted(focal_pts.items()):
        lon, lat = float(np.mean([x[0] for x in pts])), float(np.mean([x[1] for x in pts]))
        n = len(pts)
        size = 22 + 5.5 * min(n, 24)
        if site in featured_sites:
            ax.scatter(lon, lat, s=size + 44, marker="*", c="#d97706", edgecolors="#78350f", linewidths=0.85, zorder=6)
        elif site in kin_sites:
            ax.scatter(lon, lat, s=size, c="#c0392b", alpha=0.88, edgecolors="#641e16", linewidths=0.75, zorder=4)
        else:
            ax.scatter(lon, lat, s=size, c="#2563eb", alpha=0.72, edgecolors="#1e3a8a", linewidths=0.5, zorder=3)

    def site_xy(name):
        pts = focal_pts.get(name) or seam_pts.get(name)
        return float(np.mean([x[0] for x in pts])), float(np.mean([x[1] for x in pts]))

    # Dashed line for rejected Norwich x Sint-Truiden asymmetric background
    nx, ny = site_xy("Norwich")
    sx, sy = site_xy("Sint-Truiden Groenmarkt")
    ax.plot([nx, sx], [ny, sy], ls="--", lw=1.1, color="#64748b", alpha=0.8, zorder=3)

    ann_a = [
        ("West Heslerton\n(6-kin archive)", site_xy("West Heslerton"), (-5.6, 56.8), False),
        ("Oakington (2-pub)\nCambridgeshire & Ely", site_xy("Cambridgeshire"), (-6.2, 52.5), True),
        ("Eastry\n(4-kin, admixed)", site_xy("Eastry"), (-4.2, 48.8), True),
        ("Norwich\n(5 jewish anchors)", site_xy("Norwich"), (1.8, 59.2), False),
        ("Koksijde\n(S06 distinct)", site_xy("Koksijde"), (5.8, 57.4), False),
        ("Sint-Truiden\n(11 dup holds +\nST0027×ST2101)", site_xy("Sint-Truiden Groenmarkt"), (8.6, 54.4), True),
        ("Metz / Moselle\n(5 PRJEB53564 mt)", site_xy("Sablon"), (8.2, 46.2), False),
    ]
    for txt, xy, xytext, hi in ann_a:
        col, ec = ("#92400e", "#d97706") if hi else ("#334155", "#64748b")
        fc = "#fffbeb" if hi else "#f8fafc"
        if "West Heslerton" in txt or "Koksijde" in txt:
            col, ec, fc = "#7b241c", "#c0392b", "#fff5f5"
        ax.annotate(
            txt, xy=xy, xytext=xytext, fontsize=6.8, fontweight="bold" if hi else "normal",
            color=col, ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.22", fc=fc, ec=ec, lw=0.65, alpha=0.93),
            arrowprops=dict(arrowstyle="-", color=ec, lw=0.75, shrinkA=2, shrinkB=4),
            zorder=8,
        )
    ax.text(3.3, 52.7, "asymmetric\n(rejected)", fontsize=6.2, color="#475569", ha="center", style="italic")

    ax.set_xlim(-11.8, 12.6)
    ax.set_ylim(43.2, 61.5)
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    ax.set_title("A. Medieval & Early Modern NW Europe (879 focal)")
    ax.grid(True, ls=":", alpha=0.3)

    handles_a = [
        ax.scatter([], [], s=55, marker="*", c="#d97706", edgecolors="#78350f", label="Highlighted / unannotated kindred"),
        ax.scatter([], [], s=34, c="#c0392b", edgecolors="#641e16", label="Archive kin site"),
        ax.scatter([], [], s=30, c="#2563eb", edgecolors="#1e3a8a", label="Other focal site (400–1850 CE)"),
        ax.scatter([], [], s=18, c="#cbd5e1", edgecolors="#94a3b8", label="Read-only seam anchor (124)"),
    ]
    ax.legend(handles=handles_a, loc="lower left", fontsize=6.6, frameon=True, framealpha=0.92)

    # --- Panel B: Adaptive Screen z vs z_tv ---
    ax = axes[1]
    ax.axvline(4.43, ls="--", lw=0.9, color="#94a3b8")
    ax.axhline(2.0, ls="--", lw=0.9, color="#94a3b8")

    for r in main_leads:
        if r["z"] == "NA" or r["z_tv"] == "NA":
            continue
        zv, ztv = float(r["z"]), float(r["z_tv"])
        is_focal = (r["group_a"] == "focal" and r["group_b"] == "focal")
        if is_focal and int(r["trigger"]) == 1 and r["recorded"] != "-":
            ax.scatter(zv, ztv, s=46, c="#c0392b", alpha=0.85, edgecolors="#641e16", lw=0.7, zorder=4)
        elif not is_focal and int(r["trigger"]) == 1 and r["recorded"] != "-":
            ax.scatter(zv, ztv, s=44, marker="D", c="#0d9488", alpha=0.85, edgecolors="#134e4a", lw=0.7, zorder=4)
        elif is_focal and int(r["trigger"]) == 1 and int(r["joint"]) == 1 and r["recorded"] == "-":
            ax.scatter(zv, ztv, s=86, marker="*", c="#d97706", edgecolors="#78350f", lw=0.85, zorder=7)
        elif (r["a"], r["b"]) in (("I0769", "OAI006"), ("EAS003", "EAS006")):
            ax.scatter(zv, ztv, s=64, marker="s", c="#7c3aed", edgecolors="#4c1d95", lw=0.8, zorder=7)
        elif r["original"] == "asymmetric":
            ax.scatter(zv, ztv, s=42, marker="x", c="#64748b", alpha=0.8, lw=1.2, zorder=3)
        else:
            ax.scatter(zv, ztv, s=28, c="#cbd5e1", edgecolors="#94a3b8", lw=0.5, zorder=2)

    ann_b = [
        ("ST0027×ST2101\n(Sint-Truiden 1st-deg)", (36.32, 29.76), (25.5, 36.2)),
        ("EAS001/002×EAS003\n(Eastry 4-kin)", (15.54, 12.51), (18.5, 25.5)),
        ("Cambridgeshire (3)\n& ELY001×ELY002", (9.96, 6.14), (32.5, 8.8)),
        ("I0769×OAI006\n(Oakington 2-pub)", (4.49, 3.08), (9.5, 19.8)),
        ("Norwich×Sint-Truiden\n(33 asymmetric, 0 cM)", (10.43, 4.64), (18.0, -0.5)),
    ]
    for txt, xy, xytext in ann_b:
        ax.annotate(
            txt, xy=xy, xytext=xytext, fontsize=6.7, color="#1e293b", ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.20", fc="#f8fafc", ec="#cbd5e1", lw=0.6, alpha=0.92),
            arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.7, shrinkA=2, shrinkB=4),
            zorder=8,
        )

    handles_b = [
        ax.scatter([], [], s=46, c="#c0392b", edgecolors="#641e16", label="Focal AADR control (52/53)"),
        ax.scatter([], [], s=44, marker="D", c="#0d9488", edgecolors="#134e4a", label="Seam AADR control (15/15)"),
        ax.scatter([], [], s=82, marker="*", c="#d97706", edgecolors="#78350f", label="Unannotated 12 cM link (7)"),
        ax.scatter([], [], s=58, marker="s", c="#7c3aed", edgecolors="#4c1d95", label="2-pub / admixed distant (2)"),
        ax.scatter([], [], s=42, marker="x", c="#64748b", lw=1.3, label="Rejected asymmetric (33)"),
    ]
    ax.legend(handles=handles_b, loc="upper left", fontsize=6.6, frameon=True, framealpha=0.92)
    ax.set_xlim(-1.0, 47.0)
    ax.set_ylim(-2.8, 41.5)
    ax.set_xlabel("Adaptive regional Z (all SNPs)")
    ax.set_ylabel("Adaptive regional Z (transversions)")
    ax.set_title("B. Adaptive Kinship Screen (main fit, n = 1,003)")
    ax.grid(True, ls=":", alpha=0.3)

    # --- Panel C: Distant-Kinship Validation & Rejection ---
    ax = axes[2]
    dmap = {(r["a"], r["b"]): r for r in distant}
    selected = [
        ("EAS002", "EAS003", "Eastry EAS002×EAS003\n(160.6 cM 4-way)"),
        ("cambridgeshire905", "cambridgeshire950", "Cambs 905×950\n(70.3 cM 4-way)"),
        ("cambridgeshire936", "cambridgeshire952", "Cambs 936×952\n(86.3 cM 4-way)"),
        ("EAS003", "EAS006", "Eastry EAS003×EAS006\n(131.0 cM 4-way)"),
        ("ELY001", "ELY002", "Ely ELY001×ELY002\n(17/17 seeds)"),
        ("cambridgeshire911", "cambridgeshire914", "Cambs 911×914\n(4-kin bridge)"),
        ("I0769", "OAI006", "Oakington I0769×OAI006\n(2-pub, 53.7 cM 4-way)"),
        ("SB605", "ST2299", "Norwich×Sint-Truiden\n(rejected, 0 cM 4-way)"),
    ]
    labels, all_ll, tv_ll, loco_tags = [], [], [], []
    for a, b, lab in selected:
        r = dmap.get((a, b)) or dmap.get((b, a))
        if not r:
            continue
        labels.append(lab)
        all_ll.append(max(0.0, float(r["gk_all_llr"])))
        tv_ll.append(max(0.0, float(r["gk_tv_llr"])))
        la, lt = r["loco_all_same"], r["loco_tv_same"]
        if a == "SB605":
            loco_tags.append("asymmetric")
        else:
            loco_tags.append(f"LOCO {la}/{lt}")

    y = np.arange(len(labels))
    h = 0.36
    ax.barh(y - h / 2, all_ll, height=h, color="#3b82f6", label="Genetic Kinship LLR (all SNPs)")
    ax.barh(y + h / 2, tv_ll, height=h, color="#ea861a", label="Genetic Kinship LLR (transversions)")
    ax.axvline(25.0, ls="--", lw=0.85, color="#3b82f6", alpha=0.55)
    ax.axvline(12.0, ls=":", lw=0.95, color="#ea861a", alpha=0.75)

    for yi, (va, vt, tag) in enumerate(zip(all_ll, tv_ll, loco_tags)):
        ax.text(max(va, vt) + 3.0, yi, tag, va="center", ha="left", fontsize=6.6, color="#334155")

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.0)
    ax.invert_yaxis()
    ax.set_xlim(0, 218)
    ax.set_xlabel("Pairwise log-likelihood ratio over unrelated (Genetic Kinship)")
    ax.set_title("C. Distant-Kinship Audit & Ancestry Exclusions")
    ax.legend(loc="lower right", fontsize=6.7, frameon=True, framealpha=0.92)
    ax.grid(True, axis="x", ls=":", alpha=0.3)

    fig.suptitle(
        "Study 45: Medieval & Early Modern Northwestern Europe Kinship Network (AADR v66.p1, 400–1850 CE, n = 879 focal)",
        fontsize=11.0, fontweight="bold", y=0.96,
    )

    for ext in ("png", "pdf"):
        out_p = FIG / f"study45_medieval_nw_europe.{ext}"
        fig.savefig(out_p, dpi=220)
        print(f"Saved {out_p}")


if __name__ == "__main__":
    main()
