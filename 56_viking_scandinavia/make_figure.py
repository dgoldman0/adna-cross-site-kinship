#!/usr/bin/env python3
"""Build 4-panel summary figure for Study 56 (56_viking_scandinavia)."""
from __future__ import annotations

from collections import Counter
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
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
    summary = read_tsv(OUT / "panel_summary.tsv")[0]

    plt.rcParams.update({
        "font.size": 8.5,
        "axes.titlesize": 9.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.4,
        "figure.dpi": 180,
    })

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6), constrained_layout=True)

    # --- Panel A: Geographic & UDG composition of 575 unique focal individuals ---
    ax = axes[0, 0]
    ctry_all = Counter(r["country"] for r in people)
    ctry_minus = Counter(r["country"] for r in people if "minus" in r["udg"].lower())
    ctry_unrec = Counter(r["country"] for r in people if r["udg"].strip() in ("", "..", "n/a"))
    ctry_other = Counter(
        r["country"] for r in people
        if "minus" not in r["udg"].lower() and r["udg"].strip() not in ("", "..", "n/a")
    )
    top_ctrys = [c for c, _ in ctry_all.most_common(10)]
    other_ctrys = [c for c in ctry_all if c not in top_ctrys]
    labels_a = top_ctrys + (["Other (4)"] if other_ctrys else [])
    y_a = np.arange(len(labels_a))[::-1]
    v_minus = [ctry_minus[c] for c in top_ctrys] + ([sum(ctry_minus[c] for c in other_ctrys)] if other_ctrys else [])
    v_unrec = [ctry_unrec[c] for c in top_ctrys] + ([sum(ctry_unrec[c] for c in other_ctrys)] if other_ctrys else [])
    v_other = [ctry_other[c] for c in top_ctrys] + ([sum(ctry_other[c] for c in other_ctrys)] if other_ctrys else [])

    ax.barh(y_a, v_minus, color="#c85a32", label="UDG=minus (342)")
    ax.barh(y_a, v_unrec, left=v_minus, color="#5b8db8", label="UDG unrecorded shotgun (222)")
    ax.barh(y_a, v_other, left=np.array(v_minus) + np.array(v_unrec), color="#3b9a6f", label="UDG half/USER (11)")
    for yi, tot in zip(y_a, np.array(v_minus) + np.array(v_unrec) + np.array(v_other)):
        ax.text(tot + 2.5, yi, str(int(tot)), va="center", ha="left", fontsize=7.5)
    ax.set_yticks(y_a)
    ax.set_yticklabels(labels_a)
    ax.set_xlim(0, max(v_minus[0] + v_unrec[0] + v_other[0], 160) * 1.18)
    ax.set_xlabel("Unique focal individuals (n = 575)")
    ax.set_title("A. Cohort Composition & UDG Guard (575 Unique Profiles)")
    ax.legend(loc="lower right", frameon=True, framealpha=0.92)
    ax.grid(axis="x", linestyle=":", alpha=0.45)

    # --- Panel B: Within-site baseline audit (all-SNP vs TV median ratio) ---
    ax = axes[0, 1]
    ws_plot = [
        r for r in ws
        if r["main_median_ratio_all"] != "NA" and int(r["n_scored_pairs_main"]) >= 20
    ][:14]
    y_b = np.arange(len(ws_plot))[::-1]
    med_all = [float(r["main_median_ratio_all"]) for r in ws_plot]
    med_tv = [float(r["main_median_ratio_tv"]) for r in ws_plot]
    site_lbls = [f"{r['site'][:17]} ({r['country'][:2]}, n={r['n_focal']})" for r in ws_plot]

    ax.axvline(1.0, color="#444444", linestyle="--", linewidth=0.9, alpha=0.7)
    ax.axvline(0.990, color="#c85a32", linestyle=":", linewidth=1.0, alpha=0.85, label="Compression flag (0.990)")
    for yi, ma, mt in zip(y_b, med_all, med_tv):
        ax.plot([ma, mt], [yi, yi], color="#888888", linewidth=1.1, alpha=0.65, zorder=2)
    ax.scatter(med_all, y_b, color="#2b5c8f", s=34, zorder=3, label="Main all-SNP median")
    ax.scatter(med_tv, y_b, color="#d97724", marker="D", s=28, zorder=4, label="Main TV median")
    ax.set_yticks(y_b)
    ax.set_yticklabels(site_lbls)
    ax.set_xlim(0.978, 1.015)
    ax.set_xlabel("Median within-site adjusted mismatch ratio")
    ax.set_title("B. Within-Site Baselines (29/30 Uncompressed; Santok Rebound)", fontsize=8.8)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92)
    ax.grid(axis="x", linestyle=":", alpha=0.45)

    # --- Panel C: Stage-2 separation (GK TV LLR vs 4-way TV IBD across 53 targets) ---
    ax = axes[1, 0]
    cat_style = {
        "within_link": ("#1f77b4", "o", "Within-panel 4-way / AK links"),
        "xpanel_link": ("#d62728", "s", "Cross-panel measured seams (K1, C1, Bodzia)"),
        "validated_arm": ("#2ca02c", "^", "Validated recorded / lead arms (22/22 LOCO)"),
        "mixture_hold": ("#9467bd", "X", "Cross-library mixture hold (PCA0333×0386)"),
        "unrelated": ("#7f7f7f", "d", "Unresolved / unrelated background (0 cM)"),
    }
    plotted_cats: set[str] = set()
    annotated_pts = []
    for r in s2:
        v = r["verdict"]
        if v in ("validated_within_cohort_cross_site_link", "validated_within_cohort_20of20_link", "validated_within_cohort_4way_link"):
            ck = "within_link"
        elif v == "validated_cross_panel_link":
            ck = "xpanel_link"
        elif v in ("validated_cross_panel_recorded", "validated_cross_panel_lead", "validated_within_cohort_recorded_low_ov", "validated_within_cohort_lead"):
            ck = "validated_arm"
        elif v == "cross_library_mixture_hold":
            ck = "mixture_hold"
        else:
            ck = "unrelated"
        cm4 = max(float(r["global_4way_cm"] or 0), float(r["nordic_4way_cm"] or 0))
        gk_tv = max(0.0, float(r["gk_llr_tv"] or 0))
        col, mk, lbl = cat_style[ck]
        ax.scatter(
            gk_tv, cm4, c=col, marker=mk, s=46 if ck != "unrelated" else 26,
            alpha=0.9 if ck != "unrelated" else 0.55,
            edgecolors="white" if ck != "unrelated" else "none", linewidths=0.4,
            label=lbl if ck not in plotted_cats else None, zorder=4 if ck != "unrelated" else 2,
        )
        plotted_cats.add(ck)
        if cm4 >= 38.0 or (r["a"] == "VK20.SG" and r["b"] == "wes056.SG") or ck == "mixture_hold":
            annotated_pts.append((gk_tv, cm4, r["a"].split(".")[0] + "×" + r["b"].split(".")[0], ck))

    offsets = {
        "CGG_2_106787×CGG_2_106790_rmContam": (-70, -3),
        "VK153×VK156": (8, 4),
        "VK342×VK527": (-76, 10),
        "CGG_2_107017×CGG_2_107019": (-48, 8),
        "VK144×VK279": (8, -6),
        "VK342×VK517": (8, 5),
        "VK102×VK225": (-52, -2),
        "VK490×VK555": (8, -3),
        "VK497×VK555": (8, 2),
        "VK489×VK512": (7, 5),
        "VK484×VK554": (8, -1),
        "VK20×wes056": (58, 12),
        "PCA0333×PCA0386": (62, 30),
    }
    short_names = {
        "CGG_2_106787×CGG_2_106790_rmContam": "Kaagården (1st)",
        "CGG_2_107017×CGG_2_107019": "Nord-Rollnes",
        "VK153×VK156": "Bodzia seam",
        "VK144×VK279": "Oxford×Galgedil (K1)",
        "VK342×VK527": "Öland×Skomsta (C2)",
        "VK342×VK517": "Öland×Skomsta (C3)",
        "VK20×wes056": "Ladoga×Västerhus (C1, 205 cM ancIBD)",
        "PCA0333×PCA0386": "Mixture hold (PCA0333×0386)",
    }
    for gx, gy, key, ck in annotated_pts:
        dx, dy = offsets.get(key, (5, 5))
        txt = short_names.get(key, key)
        ax.annotate(
            txt, (gx, gy), xytext=(dx, dy), textcoords="offset points",
            fontsize=6.8, color="#222222",
            arrowprops=dict(arrowstyle="-", color="#777777", lw=0.6) if (abs(dy) > 10 or abs(dx) > 50) else None,
        )
    ax.set_xlabel("Stage-2 Genetic Kinship TV LLR")
    ax.set_ylabel("0/135-null 4-way TV IBD (cM)")
    ax.set_xlim(-6, 218)
    ax.set_ylim(-14, 248)
    ax.set_title("C. Stage-2 Validation Across 53 Within-Cohort & Cross-Panel Targets", fontsize=8.8)
    ax.legend(loc="upper right", fontsize=6.4, frameon=True, framealpha=0.92, borderpad=0.32, handletextpad=0.35)
    ax.grid(True, linestyle=":", alpha=0.45)

    # --- Panel D: Portable Export & Registry Integration Summary ---
    ax = axes[1, 1]
    cats_d = [
        "Main panel\npeople",
        "Main panel\nlinks (arms)",
        "Seam layer\nsegs (arms)",
        "Trees.tsv\nadded nodes",
    ]
    # Use clean grouped visual summary of Study 56 outputs + network deltas
    bars_labels = [
        "Main panel: 20/20 AK links",
        "Main panel: TV cross-site links (C2/C3)",
        "Main panel: Stage-2 4-way TV links",
        "Main panel: recorded + lead arms",
        "Seam layer: cross-panel link segs (3 pairs)",
        "Seam layer: cross-panel recorded + lead arms",
        "Seam layer: explicit mixture hold arm",
        "Dup guard: within-cohort Danish holds",
        "Dup guard: cross-panel duplicates",
    ]
    bars_vals = [
        int(summary["panel_links_main_20of20"]),
        int(summary["panel_links_tv_cross_site"]),
        int(summary["panel_links_stage2_4way"]),
        int(summary["evidence_arms_total"]) - int(summary["panel_links_total"]),
        int(summary["seam_link_segments"]),
        int(summary["seam_arms_total"]) - int(summary["seam_linked_pairs"]) - int(summary["seam_hold_arms"]),
        int(summary["seam_hold_arms"]),
        int(summary["duplicate_clusters"]),
        int(summary["cross_panel_duplicates"]),
    ]
    bars_cols = [
        "#1f77b4", "#2b8cbe", "#4eb3d3", "#7bccc4",
        "#d62728", "#e6550d", "#9467bd", "#8c564b", "#3b9a6f",
    ]
    y_d = np.arange(len(bars_labels))[::-1]
    ax.barh(y_d, bars_vals, color=bars_cols)
    for yi, val in zip(y_d, bars_vals):
        ax.text(val + 0.35, yi, str(val), va="center", ha="left", fontsize=7.8, fontweight="bold")
    ax.set_yticks(y_d)
    ax.set_yticklabels(bars_labels)
    ax.set_xlim(0, max(bars_vals) + 4)
    ax.set_xlabel("Count")
    ax.set_title(
        f"D. Portable Export Summary (trees.tsv: {int(summary['trees_before']):,} → {int(summary['trees_after']):,})",
        fontsize=8.8,
    )
    ax.grid(axis="x", linestyle=":", alpha=0.45)

    fig.suptitle(
        "Study 56 — Viking-Age & Early Medieval Nordic–Baltic Panel (575 People, 22 Panel Links, 19 Cross-Panel Seam Arms)",
        fontsize=11.0,
        fontweight="bold",
    )

    out_png = FIG / "study56_viking_scandinavia.png"
    out_pdf = FIG / "study56_viking_scandinavia.pdf"
    fig.savefig(out_png, dpi=200)
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"Wrote {out_png} ({out_png.stat().st_size} B) and {out_pdf} ({out_pdf.stat().st_size} B)")


if __name__ == "__main__":
    main()
