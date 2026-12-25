#!/usr/bin/env python3
"""Build 4-panel summary figure for Study 55 (55_pan_mediterranean)."""
from __future__ import annotations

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


def load_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> int:
    comp = [r for r in load_tsv(OUT / "single_panel_comparison.tsv") if r["sp_triggers"] != "NA" and r["panel"] != "TOTAL_7_REGIONAL"]
    base = load_tsv(OUT / "within_site_baselines.tsv")
    s2 = load_tsv(OUT / "stage2_audit.tsv")

    plt.rcParams.update({
        "font.size": 8.8,
        "axes.titlesize": 10.0,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.2), dpi=220)
    fig.subplots_adjust(left=0.08, right=0.97, top=0.90, bottom=0.09, wspace=0.28, hspace=0.38)
    fig.suptitle(
        "Study 55: Unified Pan-Mediterranean Adaptive Kinship Screen (n = 1,606; 1,278,623 scored pairs)",
        fontsize=12.5, fontweight="bold", y=0.965,
    )

    # --- Panel A: Single-panel vs Pan-Med recovery & gains across 7 regional studies ---
    ax = axes[0, 0]
    short_names = {
        "aegean_anatolia_ba": "Aegean–Anat. BA",
        "punic_greek_med": "Punic / Greek",
        "roman_iberia": "Roman Iberia",
        "roman_italy": "Roman Italy",
        "roman_balkans": "Roman Balkans",
        "roman_anatolia": "Roman Anatolia",
        "medieval_mediterranean": "Medieval Med.",
    }
    labels = [short_names[r["panel"]] for r in comp]
    x = np.arange(len(comp))
    w = 0.25
    sp_t = [int(r["sp_triggers"]) for r in comp]
    pm_r = [int(r["pm_triggers_recovered"]) for r in comp]
    pm_new = [int(r["pm_gained_triggers"]) for r in comp]

    ax.bar(x - w, sp_t, width=w, color="#6b7280", label="Single-panel triggers (172)")
    ax.bar(x, pm_r, width=w, color="#1d4ed8", label="Recovered in Pan-Med (171)")
    ax.bar(x + w, pm_new, width=w, color="#d97706", label="Added in Pan-Med (+25, incl. 4 holds)")
    for i, (a, b, c) in enumerate(zip(sp_t, pm_r, pm_new)):
        if c > 0:
            ax.text(i + w, c + 0.8, f"+{c}", ha="center", va="bottom", fontsize=7.6, color="#92400e", fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=24, ha="right")
    ax.set_ylabel("Within-panel triggered pairs")
    ax.set_title("A. Recovery & Gains vs. 7 Single-Panel Screens")
    ax.set_ylim(0, max(sp_t) + 12)
    ax.legend(frameon=True, facecolor="white", edgecolor="#e5e7eb", fontsize=7.6, loc="upper right")

    # --- Panel B: Within-site adjusted mismatch baselines (IQR + p10-p90) ---
    ax = axes[0, 1]
    base_sorted = sorted(base, key=lambda r: float(r["median"]))
    y = np.arange(len(base_sorted))
    for i, r in enumerate(base_sorted):
        p10, p25, med, p75, p90 = (float(r[k]) for k in ("p10", "p25", "median", "p75", "p90"))
        is_las = r["site"] == "Lasithi"
        col = "#b91c1c" if is_las else "#0f766e"
        ax.plot([p10, p90], [i, i], color=col, lw=1.4, alpha=0.65)
        ax.plot([p25, p75], [i, i], color=col, lw=5.2, solid_capstyle="butt", alpha=0.85)
        ax.scatter([med], [i], color="white", edgecolor=col, s=36, zorder=4, lw=1.6)
        ax.text(p90 + 0.0012, i, f"{med:.4f} (n={r['n_individuals']})", va="center", ha="left", fontsize=7.6,
                color="#7f1d1d" if is_las else "#1f2937", fontweight="bold" if is_las else "normal")
    ax.axvline(1.00, color="#374151", ls=":", lw=1.0, label="Expected baseline (1.00)")
    ax.axvline(0.95, color="#dc2626", ls="--", lw=1.0, alpha=0.7, label="Trigger gate (0.95)")
    ax.set_yticks(y)
    ax.set_yticklabels([r["site"] for r in base_sorted])
    ax.set_xlim(0.945, 1.028)
    ax.set_xlabel("Within-site adjusted mismatch ratio (p10–p90, IQR, median)")
    ax.set_title("B. Within-Site Calibration Across 8 Benchmark Cemeteries")
    ax.legend(frameon=True, facecolor="white", edgecolor="#e5e7eb", fontsize=7.4, loc="lower left")

    # --- Panel C: Stage-2 4-way IBD (local/best peers) vs Adaptive Kinship Z_all ---
    ax = axes[1, 0]
    cats_style = {
        "seam": ("#1d4ed8", "D", "Cross-panel cemetery seam (3)"),
        "rescued_4way": ("#059669", "o", "Rescued within-site >=12 cM 4-way (13)"),
        "collapsed_stable": ("#dc2626", "X", "Pan-Med stable -> 0 cM on local peers (5)"),
        "other_within": ("#9ca3af", "s", "Other within-site / genome / asymm (10)"),
        "cross_null": ("#6b21a8", "^", "Relaxed cross-panel / cross-site null (11)"),
    }
    plotted_labels = set()
    annotated = []
    for r in s2:
        cat = r["category"]
        z = float(r["ak_z"])
        # Use Aegean-matched 4-way where run, else global 4-way
        fw = float(r["aegean_4way_cm"]) if r["aegean_4way_cm"] != "" else float(r["total_4way_cm"])
        st = r["ak_stability"]
        if cat == "cross_panel_trigger":
            grp = "seam"
        elif cat in ("cross_panel_relaxed", "within_relaxed_diff_site"):
            grp = "cross_null"
        elif fw >= 12.0:
            grp = "rescued_4way"
        elif st == "stable" and fw == 0.0:
            grp = "collapsed_stable"
        else:
            grp = "other_within"
        col, mk, lbl = cats_style[grp]
        kw = dict(color=col, marker=mk, s=54 if grp != "other_within" else 34, alpha=0.9, edgecolor="white", linewidth=0.5, zorder=5 if grp in ("seam", "collapsed_stable", "rescued_4way") else 3)
        if lbl not in plotted_labels:
            kw["label"] = lbl
            plotted_labels.add(lbl)
        # Plot log1p(4way) on y so 0 cM and 30–3375 cM both read cleanly
        yval = np.log10(fw + 1.0)
        ax.scatter([z], [yval], **kw)
        pair_tag = f"{r['a'].split('.')[0]}×{r['b'].split('.')[0]}"
        if pair_tag in ("I6566×I6570", "HGC006-035×HGC017-023-029", "HGC011×I0073", "I23995×I23996", "syr005×syr013", "TAQ005×TAQ015", "I14790×I14791", "CL93×CL97", "I10264×I2198"):
            annotated.append((z, yval, pair_tag, grp))

    offsets = {
        "I6566×I6570": (1.8, 0.25),
        "HGC006-035×HGC017-023-029": (4.2, 0.06),
        "HGC011×I0073": (4.0, -0.18),
        "I23995×I23996": (4.5, -0.04),
        "syr005×syr013": (3.2, -0.22),
        "TAQ005×TAQ015": (-10.0, -0.45),
        "I14790×I14791": (-10.8, 0.14),
        "CL93×CL97": (-0.6, 0.56),
        "I10264×I2198": (3.6, 0.36),
    }
    for z, yv, tag, grp in annotated:
        dx, dy = offsets.get(tag, (0.6, 0.08))
        short_tag = tag.replace("HGC006-035×HGC017-023-029", "HGC006×HGC017")
        ax.annotate(
            short_tag, xy=(z, yv), xytext=(z + dx, yv + dy),
            fontsize=7.0, color="#111827",
            arrowprops=dict(arrowstyle="-", color="#6b7280", lw=0.65),
        )
    ax.axvline(4.43, color="#374151", ls="--", lw=0.9, alpha=0.7)
    ax.set_yticks([0, np.log10(13), np.log10(51), np.log10(201), np.log10(1001), np.log10(3501)])
    ax.set_yticklabels(["0", "12", "50", "200", "1,000", "3,500"])
    ax.set_xlabel("Pan-Mediterranean Adaptive Kinship Z (all markers)")
    ax.set_ylabel("Stage-2 4-way pHMM IBD (cM, log scale)")
    ax.set_title("C. Stage-2 Validation of All 42 Audited Targets")
    ax.set_xlim(2.5, 40.5)
    ax.set_ylim(-0.22, 3.85)
    ax.legend(frameon=True, facecolor="white", edgecolor="#e5e7eb", fontsize=6.9, loc="center right")

    # --- Panel D: Peer-drift audit on 5 Lasithi pairs (Global 0/30 vs Aegean 12-15/30 Lasithi peers) ---
    ax = axes[1, 1]
    las5 = [r for r in s2 if r["aegean_4way_cm"] != ""]
    las5.sort(key=lambda r: float(r["aegean_4way_cm"]))
    y5 = np.arange(len(las5))
    h = 0.34
    glob_cm = [float(r["total_4way_cm"]) for r in las5]
    aeg_cm = [float(r["aegean_4way_cm"]) for r in las5]
    ax.barh(y5 + h / 2, glob_cm, height=h, color="#94a3b8", label="Global peers (0/30 Lasithi; Spain/Carthage drift)")
    ax.barh(y5 - h / 2, aeg_cm, height=h, color="#059669", label="Aegean peers (12–15/30 Lasithi, 23–30/30 Greece)")
    for i, (g, a, r) in enumerate(zip(glob_cm, aeg_cm, las5)):
        ax.text(g + 6, i + h / 2, f"{g:.1f} cM", va="center", fontsize=7.6, color="#475569")
        col_a = "#065f46" if a > 0 else "#b91c1c"
        ax.text(a + 6, i - h / 2, f"{a:.1f} cM (sub={float(r['aegean_sub_median']):.3f})", va="center", fontsize=7.6, color=col_a, fontweight="bold")
    ax.set_yticks(y5)
    ax.set_yticklabels([f"{r['a'].split('.')[0]} × {r['b'].split('.')[0]}" for r in las5])
    ax.set_xlabel("Stage-2 4-way pHMM IBD (cM)")
    ax.set_title("D. Peer-Drift Sensitivity on 5 Lasithi Minoan Cave Pairs")
    ax.set_xlim(0, 560)
    ax.legend(frameon=True, facecolor="white", edgecolor="#e5e7eb", fontsize=7.4, loc="lower right")

    fig.savefig(FIG / "study55_pan_mediterranean.png", dpi=220)
    fig.savefig(FIG / "study55_pan_mediterranean.pdf")
    print("Wrote figures/study55_pan_mediterranean.{png,pdf}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
