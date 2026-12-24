#!/usr/bin/env python3
"""Generate summary figure for Study 54 (54_slavic_period/figures/slavic_period_summary.png)
from tracked TSV outputs in 54_slavic_period/outputs/.
"""
from __future__ import annotations

from collections import Counter
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def rd(name: str) -> list[dict[str, str]]:
    with (OUT / name).open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    people = rd("people.tsv")
    focal = [r for r in people if r["group"] == "focal"]
    ident = rd("identity.tsv")
    dup_cl = rd("duplicate_clusters.tsv")
    ml = rd("main_leads.tsv")
    mw = rd("main_windows.tsv")
    tl = rd("tv_only_leads.tsv")
    tw = rd("tv_only_windows.tsv")
    s2 = rd("cross_panel_and_stage2.tsv")
    clusters = rd("clusters.tsv")

    mt_disc_clusters = {r["cluster_id"] for r in dup_cl if r["mt_discordant"] == "1"}

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.8,
        "axes.titlesize": 10.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(2, 2, figsize=(14.4, 9.8), dpi=200)
    fig.subplots_adjust(left=0.14, right=0.975, top=0.90, bottom=0.075, wspace=0.23, hspace=0.33)

    fig.suptitle(
        "Study 54: 2025_Gretzinger_SlavicPeriod — Duplicate Audit, Transversion-Gated Kinship & Cross-Site Bridges",
        fontsize=12.4, fontweight="bold", y=0.965,
    )
    fig.text(
        0.5, 0.935,
        "492 deduplicated unique individuals (from 526 >=20k profiles; 522/526 UDG=minus) | 0 cross-panel links vs 27-panel release (8,173 profiles) | 335 12-cM links across 42 clusters",
        ha="center", fontsize=8.8, color="#444444",
    )

    # ------------------------------------------------------------------
    # Panel A: 22-autosome duplicate-skeleton audit vs .janno typos
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    cats = [
        ("Annotated\nidentical\n(mt ok)", [], "#2b6cb0"),
        ("Annotated\nidentical\n(mt disc.)", [], "#dd6b20"),
        ("Unannotated\n22-chr / sparse\nhold", [], "#c53030"),
        (".janno typo\n(autosomal\nunrelated)", [], "#718096"),
    ]
    typo_ratios = {
        ("BBC033", "OBM004"): 1.011,
        ("NDW039", "NDW106"): 0.993,
        ("NDW039", "NDW170"): 1.010,
        ("NDW118", "NDW131"): 1.000,
    }
    for r in ident:
        pk = tuple(sorted((r["a"], r["b"])))
        if r["status"] == "janno_typo_unrelated":
            cats[3][1].append(typo_ratios.get(pk, 1.00))
        elif r["janno_identical"] == "0":
            cats[2][1].append(float(r["median_ratio"]))
        elif r["cluster_id"] in mt_disc_clusters:
            cats[1][1].append(float(r["median_ratio"]))
        else:
            cats[0][1].append(float(r["median_ratio"]))

    rng = np.random.default_rng(54)
    ax.axhspan(0.42, 0.65, color="#fed7d7", alpha=0.35, zorder=0)
    ax.axhline(0.65, color="#c53030", ls="--", lw=1.0, zorder=1)
    ax.axhline(1.00, color="#718096", ls=":", lw=1.0, zorder=1)
    for idx_c, (lbl, vals, col) in enumerate(cats):
        xs = idx_c + rng.uniform(-0.18, 0.18, size=len(vals))
        ax.scatter(xs, vals, s=40, color=col, alpha=0.88, edgecolors="white", linewidths=0.5, zorder=3)
        ax.text(idx_c, 1.065 if idx_c == 3 else (max(vals) + 0.045), f"n = {len(vals)}",
                ha="center", va="bottom", fontsize=8.3, fontweight="bold", color=col)

    ax.set_xticks(range(len(cats)))
    ax.set_xticklabels([c[0] for c in cats], fontsize=8.0)
    ax.set_ylim(0.38, 1.15)
    ax.set_ylabel("Median 22-autosome mismatch ratio (p0 / baseline)")
    ax.set_title("A. 22-Autosome Duplicate Audit vs .janno Annotations")
    ax.text(0.03, 0.665, "Duplicate hold threshold (0.65)", fontsize=7.6, color="#9b2c2c")
    ax.text(3.0, 0.87, "BBC033xOBM004\nNDW039x106/170\nNDW118xNDW131",
            ha="center", va="top", fontsize=7.2, color="#4a5568",
            bbox=dict(boxstyle="round,pad=0.25", fc="#edf2f7", ec="#cbd5e0", lw=0.7))

    # ------------------------------------------------------------------
    # Panel B: Main vs TV-only Adaptive Kinship Z-scores (UDG=minus gate)
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    mw_set = {
        tuple(sorted((r["a"], r["b"]))) for r in ml
        if r["reproducible"] == "1" and r["trigger"] == "1" and r["joint"] == "1"
        and r["priority_votes_fwd"] == r["priority_votes_rev"]
        and r["priority_window_fwd"] == r["priority_window_rev"]
        and int(r["priority_votes_fwd"]) >= 11
    }
    tw_by = {tuple(sorted((w["a"], w["b"]))): w for w in tw}
    mw_by = {tuple(sorted((w["a"], w["b"]))): w for w in mw}
    main_tr_set = {tuple(sorted((r["a"], r["b"]))) for r in ml if r["trigger"] == "1"}

    pts_main_repro = []
    pts_main_other = []
    pts_cs = []
    for r in ml:
        pk = tuple(sorted((r["a"], r["b"])))
        za = float(r["z"])
        zt = float(r["tv_only_z"]) if r["tv_only_z"] != "NA" else float(r["z_tv"])
        if r["geo"] == "cross_site":
            pts_cs.append((za, zt, f"{r['a']}x{r['b']}", r["reproducible"] == "1"))
        elif pk in mw_set and pk in mw_by and int(mw_by[pk]["both_alleles_excess"]) == 1 and float(mw_by[pk]["tv_observed"]) < float(mw_by[pk]["tv_expected"]):
            pts_main_repro.append((za, zt))
        else:
            pts_main_other.append((za, zt))

    pts_rescued = []
    for r in tl:
        pk = tuple(sorted((r["a"], r["b"])))
        if pk in main_tr_set:
            continue
        w = tw_by.get(pk)
        if (
            r["trigger"] == "1" and r["reproducible"] == "1" and r["joint"] == "1"
            and w is not None and int(w["both_alleles_excess"]) == 1
            and float(w["tv_observed"]) < float(w["tv_expected"])
            and int(r["date_gap_yr"]) <= 100
        ):
            pts_rescued.append(float(r["z"]))

    pts_cp = [(float(r["main_z"]), float(r["tv_only_z"]), f"{r['a']}x{r['b']}") for r in s2 if r["scope"] == "cross_panel"]

    ax.axvspan(0.0, 2.2, color="#fefcbf", alpha=0.45, zorder=0)
    ax.axvline(4.43, color="#a0aec0", ls="--", lw=0.8)
    ax.axhline(4.43, color="#a0aec0", ls="--", lw=0.8)

    if pts_main_other:
        ax.scatter([p[0] for p in pts_main_other], [p[1] for p in pts_main_other],
                   s=16, color="#cbd5e0", alpha=0.8, label=f"Other main within-site ({len(pts_main_other)})", zorder=2)
    if pts_main_repro:
        ax.scatter([p[0] for p in pts_main_repro], [p[1] for p in pts_main_repro],
                   s=22, color="#2b6cb0", alpha=0.72, label=f"Main within-site 12-cM ({len(pts_main_repro)})", zorder=3)
    if pts_rescued:
        rx = rng.uniform(0.45, 1.75, size=len(pts_rescued))
        ax.scatter(rx, pts_rescued, s=26, color="#d69e2e", marker="^", alpha=0.9,
                   edgecolors="#744210", linewidths=0.4,
                   label=f"tv_only-rescued NDW R1a ({len(pts_rescued)})", zorder=4)
    if pts_cs:
        ax.scatter([p[0] for p in pts_cs], [p[1] for p in pts_cs],
                   s=55, color="#c53030", marker="D", edgecolors="white", linewidths=0.6,
                   label=f"Niederwünsch<->Steuden ({len(pts_cs)}; 2 at 12 cM)", zorder=5)
    if pts_cp:
        ax.scatter([p[0] for p in pts_cp], [p[1] for p in pts_cp],
                   s=52, color="#2d3748", marker="X",
                   label=f"Cross-panel null ({len(pts_cp)})", zorder=5)

    ax.annotate("NDW159xSDN010\n(chr5 12cM both)", xy=(10.77, 6.79), xytext=(15.5, 5.2),
                fontsize=7.3, color="#9b2c2c", fontweight="bold",
                arrowprops=dict(arrowstyle="->", color="#9b2c2c", lw=0.8))
    ax.annotate("NDW061xSDN022\n(3rd-deg, mt=I2a)", xy=(5.01, 3.35), xytext=(11.5, 1.1),
                fontsize=7.2, color="#9b2c2c",
                arrowprops=dict(arrowstyle="->", color="#9b2c2c", lw=0.8))
    ax.text(1.1, 30.2, "Main\nfold-hold", ha="center", va="top", fontsize=7.0, color="#744210")

    ax.set_xlim(0, 44)
    ax.set_ylim(0, 32)
    ax.set_xlabel("Main screen Z-score (all-SNP; 543k sites)")
    ax.set_ylabel("Strict tv_only screen Z-score (105k TV sites)")
    ax.set_title("B. Transversion Replication & Niederwünsch R1a Rescue")
    ax.legend(loc="lower right", fontsize=7.0, frameon=True, framealpha=0.94)

    # ------------------------------------------------------------------
    # Panel C: Site-level recovery of clustered individuals & 12-cM links
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    focal_by_site = Counter(r["site"] for r in focal)
    clustered_ids = set()
    for c in clusters:
        for m in c["members"].split(","):
            clustered_ids.add(m)
    clust_by_site = Counter(r["site"] for r in focal if r["genetic_id"] in clustered_ids)

    site_order = [s for s, n in focal_by_site.most_common() if n >= 4]
    y_pos = np.arange(len(site_order))
    tot_vals = [focal_by_site[s] for s in site_order]
    cl_vals = [clust_by_site[s] for s in site_order]
    uncl_vals = [t - c for t, c in zip(tot_vals, cl_vals)]

    short_lbl = {
        "Korolivka (Korolówka)": "Korolivka (UA)",
        "Pidhirtsi (Podhorce)": "Pidhirtsi (UA)",
        "Steuden Melmesdorf": "Steuden Melm. (DE)",
        "Torčec - Cirkvišće": "Torčec (HR)",
        "Bubi's cave": "Bubi's cave (HR)",
        "Niederwünsch": "Niederwünsch (DE, SP)",
        "Velim": "Velim (HR, SP)",
        "Obermöllern": "Obermöllern (DE, MP/SP)",
        "Brücken": "Brücken (DE, MP)",
        "Deersheim": "Deersheim (DE, MP)",
        "Steuden": "Steuden (DE, SP)",
        "Gródek": "Gródek (PL, SP)",
        "Rathewitz": "Rathewitz (DE, MP)",
    }

    ax.barh(y_pos, cl_vals, color="#2b6cb0", height=0.68, label="In recovered family cluster")
    ax.barh(y_pos, uncl_vals, left=cl_vals, color="#cbd5e0", height=0.68, label="Unclustered unique individual")
    for idx_s, (t, c) in enumerate(zip(tot_vals, cl_vals)):
        pct = 100.0 * c / t if t else 0.0
        ax.text(t + 2.0, idx_s, f"{c}/{t} ({pct:.0f}%)", va="center", ha="left", fontsize=7.6, color="#2d3748")

    ax.set_yticks(y_pos)
    ax.set_yticklabels([short_lbl.get(s, s) for s in site_order], fontsize=7.9)
    ax.invert_yaxis()
    ax.set_xlim(0, max(tot_vals) * 1.28)
    ax.set_xlabel("Deduplicated unique individuals (n >= 4 per site)")
    ax.set_title("C. Cemetery Clustering Across Slavic vs Migration Period Sites")
    ax.legend(loc="lower right", fontsize=7.6, frameon=True, framealpha=0.92)

    # ------------------------------------------------------------------
    # Panel D: Two Niederwünsch <-> Steuden female-exogamy pedigrees
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    ax.set_xlim(0, 10.6)
    ax.set_ylim(-0.6, 10.6)
    ax.axis("off")
    ax.set_title("D. Cross-Site Female Bridges: Niederwünsch <-> Steuden (7.2 km)")

    # Background zones
    ax.add_patch(FancyBboxPatch((0.15, 0.2), 6.25, 10.1, boxstyle="round,pad=0.14",
                                fc="#ebf8ff", ec="#90cdf4", lw=1.0, zorder=0))
    ax.add_patch(FancyBboxPatch((6.85, 0.2), 3.55, 10.1, boxstyle="round,pad=0.14",
                                fc="#fff5f5", ec="#feb2b2", lw=1.0, zorder=0))
    ax.text(3.25, 9.95, "Steuden (Saxony-Anhalt)", ha="center", va="center",
            fontsize=8.6, fontweight="bold", color="#2b6cb0")
    ax.text(8.62, 9.85, "Niederwünsch\n(7.2 km SE)", ha="center", va="center",
            fontsize=8.3, fontweight="bold", color="#c53030")

    # Section divider between SP_C008 and SP_C010
    ax.plot([0.3, 10.25], [4.55, 4.55], ls=":", color="#a0aec0", lw=0.9, zorder=1)
    ax.text(0.35, 9.35, "SP_C008 (I2a1a2b1a1 patrilineage)", fontsize=7.6, fontweight="bold", color="#2c5282")
    ax.text(0.35, 4.18, "SP_C010 (mt = I2a matriline)", fontsize=7.6, fontweight="bold", color="#2c5282")

    # (x, y, sex, label, dx_lbl, dy_lbl)
    nodes = {
        # SP_C008 (top half: y in 5.0 .. 8.8)
        "SDN009": (1.25, 8.20, "M", "SDN009\nM | I2a1a2b1a1", 0.0, 0.62),
        "SDN008": (3.85, 8.45, "F", "SDN008 (F)", 0.0, 0.48),
        "SDN007": (5.55, 8.45, "M", "SDN007 (M)\nI2a1a2b1a1", 0.0, 0.56),
        "SDN010": (3.35, 6.75, "F", "SDN010 (F)", 0.0, -0.50),
        "SDN011": (1.25, 5.55, "F", "SDN011\nF | W1e1a", 0.0, -0.56),
        "NDW159": (8.85, 6.75, "F", "NDW159 (F)\n0 local kin", 0.0, -0.60),
        # SP_C010 (bottom half: y in 0.7 .. 3.8)
        "SDN013": (1.25, 2.25, "M", "SDN013\nM | U5b1e1", 0.0, -0.65),
        "SDN012": (3.15, 3.30, "F", "SDN012 (F | I2a)", 0.0, 0.46),
        "SDN014": (3.15, 1.25, "M", "SDN014 (M | I2a)", 0.0, -0.48),
        "SDN022": (5.25, 2.25, "F", "SDN022\nF | I2a", 0.0, -0.60),
        "NDW061": (8.85, 2.25, "F", "NDW061\nF | I2a (0 local)", 0.0, -0.62),
    }

    edges = [
        ("SDN009", "SDN010", "-", "#2b6cb0", 1.9, "PC (-65/-43)", 2.25, 7.62),
        ("SDN008", "SDN010", "-", "#2b6cb0", 1.9, "PC (-21/-9)", 3.88, 7.62),
        ("SDN009", "SDN011", "-", "#2b6cb0", 1.9, "PC (-57/-39)", 1.02, 6.85),
        ("SDN010", "SDN011", "--", "#4a5568", 1.1, "2nd half-sib", 2.25, 5.98),
        ("SDN008", "SDN007", "--", "#4a5568", 1.1, "2nd", 4.70, 8.48),
        ("SDN010", "NDW159", "-", "#c53030", 2.3, "2nd | chr5 12cM (18/20, TV 15/20)", 6.25, 6.98),
        ("SDN011", "NDW159", "-", "#c53030", 1.5, "2nd/3rd | chr2 12cM (20/20)", 5.65, 5.55),
        ("SDN009", "NDW159", ":", "#c53030", 1.1, "2nd GK 22/22", 6.50, 7.80),
        ("SDN013", "SDN012", "-", "#2b6cb0", 1.8, "1st", 2.08, 2.90),
        ("SDN013", "SDN014", "-", "#2b6cb0", 1.8, "1st", 2.08, 1.62),
        ("SDN012", "SDN014", "-", "#2f855a", 2.1, "SIB (+82/+22)", 3.15, 2.28),
        ("SDN012", "SDN022", "--", "#4a5568", 1.1, "2nd", 4.30, 2.92),
        ("SDN014", "SDN022", "--", "#4a5568", 1.1, "2nd", 4.30, 1.58),
        ("SDN022", "NDW061", ":", "#c53030", 2.0, "3rd | GK 39/9 LL\n22/22 LOCO | mt=I2a", 7.12, 2.55),
    ]

    for u, v, ls, col, lw, lbl, lx, ly in edges:
        x1, y1 = nodes[u][0], nodes[u][1]
        x2, y2 = nodes[v][0], nodes[v][1]
        ax.plot([x1, x2], [y1, y2], ls=ls, color=col, lw=lw, zorder=2)
        ax.text(lx, ly, lbl, ha="center", va="center", fontsize=6.4, color=col,
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.88), zorder=4)

    for k, (x, y, sex, lbl, dx, dy) in nodes.items():
        is_ndw = k.startswith("NDW")
        fc = "#fed7d7" if is_ndw else "#bee3f8"
        ec = "#c53030" if is_ndw else "#2b6cb0"
        marker = "s" if sex == "M" else "o"
        ax.scatter([x], [y], s=165, marker=marker, facecolor=fc, edgecolor=ec, linewidths=1.5, zorder=5)
        ax.text(x + dx, y + dy, lbl, ha="center", va="center", fontsize=6.6, fontweight="bold",
                color="#742a2a" if is_ndw else "#1a365d", zorder=6)

    ax.text(
        5.3, -0.30,
        "Solid red: 12-cM reproducible bridge | Dotted red: Stage-2 validated GK lead | Squares=M, Circles=F | PC/SIB: first-degree delta (all/tv)",
        ha="center", va="center", fontsize=6.4, color="#4a5568",
    )

    out_path = FIG / "slavic_period_summary.png"
    fig.savefig(out_path, dpi=200)
    plt.close(fig)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
