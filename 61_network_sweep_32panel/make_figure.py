#!/usr/bin/env python3
"""Build summary figure for Study 61 (61_network_sweep_32panel)."""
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


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> int:
    cal = {r["group"]: r for r in read_tsv(OUT / "triage/control_calibration.tsv")}
    glob = {(r["a"], r["b"]): r for r in read_tsv(OUT / "stage2/stage2_global_summary.tsv")}
    loc_rows = read_tsv(OUT / "local_sensitivity/local_sensitivity_summary.tsv")
    trio_rows = [r for r in read_tsv(OUT / "trios/trios_summary.tsv") if r["markers"] == "tv"]

    # Map each global >0 cM pair to its canonical regional local-peer cM
    pool_pref = {
        ("OST003.AG", "TGM009.AG"): "local_pure_whg",
        ("Aes1.AG", "Aes12.AG"): "local_pure_presteppe_neo",
        ("Aes18.AG", "Aes4.AG"): "local_pure_presteppe_neo",
        ("Aes10.AG", "Aes23.AG"): "local_pure_presteppe_neo",
        ("I11933.AG", "I21843.AG"): "local_pure_presteppe_neo",
        ("I10010.AG", "I8795.AG"): "local_pure_presteppe_neo",
        ("I21896.AG", "I5107.SG"): "local_pure_presteppe_neo",
        ("KH150189_KH150632_KH150636.SG", "KH150627.SG"): "local_pure_presteppe_neo",
        ("MK5001.AG", "VS5001.AG"): "local_pv_steppe",
    }
    loc_by_pair: dict[tuple[str, str], dict[str, str]] = {}
    for r in loc_rows:
        pk = tuple(sorted((r["a"], r["b"])))
        if pk in pool_pref:
            if r["local_pool"] == pool_pref[pk]:
                loc_by_pair[pk] = r
        elif pk not in loc_by_pair:
            loc_by_pair[pk] = r

    plt.rcParams.update({
        "font.size": 8.5,
        "axes.titlesize": 9.5,
        "axes.labelsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8), dpi=220)

    # Panel A: Release growth (5 -> 19 -> 22 -> 27 -> 32 panels)
    ax = axes[0, 0]
    studies = ["S27\n(5p)", "S46\n(19p)", "S49\n(22p)", "S53\n(27p)", "S57\n(29p)", "S61\n(32p)"]
    n_people = [837, 6088, 6463, 8180, 9247, 11510]
    x = np.arange(len(studies))
    bars = ax.bar(x, [v / 1000.0 for v in n_people], width=0.58, color=["#94a3b8"] * 5 + ["#1d4ed8"], edgecolor="#1e293b", linewidth=0.6)
    for idx_b, (b, v) in enumerate(zip(bars, n_people)):
        if idx_b == len(bars) - 1:
            ax.text(b.get_x() + b.get_width() / 2, b.get_height() - 0.85, f"{v:,}", ha="center", va="top", fontsize=7.6, color="white", fontweight="bold")
        else:
            ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.22, f"{v:,}", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(x)
    ax.set_xticklabels(studies)
    ax.set_ylabel("Distinct historical profiles (thousands)")
    ax.set_ylim(0, 14.2)
    ax.set_title("A. Release Growth & Cross-Panel Exact Lineages (<=180 yr)")
    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    lin_x = np.array([1, 2, 3, 5])
    lin_y = [4843, 5775, 7347, 14889]
    ax2.plot(lin_x, [v / 1000.0 for v in lin_y], marker="o", color="#b91c1c", linewidth=1.8, markersize=5, label="Cross-panel exact Y+mt")
    for xi, yi in zip(lin_x, lin_y):
        dy_l = 0.85 if xi == 5 else 0.72
        ax2.text(xi, yi / 1000.0 + dy_l, f"{yi:,}", color="#991b1b", ha="center", fontsize=7.4, fontweight="bold")
    ax2.set_ylabel("Cross-panel <=180 yr exact matches (k)", color="#991b1b")
    ax2.tick_params(axis="y", colors="#991b1b")
    ax2.set_ylim(0, 18.8)

    # Panel B: Built-in link recovery calibration (8,470-singleton basis)
    ax = axes[0, 1]
    groups = ["2", "3-5", "6-15", "16-50", "51+", "NEW_58_60", "ALL"]
    labels = ["Size 2", "3–5", "6–15", "16–50", "51+", "Studies\n58–60", "All\n(3,416)"]
    pri = [float(cal[g]["pct_primary"]) for g in groups]
    rel = [float(cal[g]["pct_relaxed"]) for g in groups]
    xb = np.arange(len(groups))
    w = 0.36
    ax.bar(xb - w / 2, pri, width=w, color="#0f766e", label="Primary (r<=0.975, z>=4.5/2.5)")
    ax.bar(xb + w / 2, rel, width=w, color="#5eead4", edgecolor="#0f766e", linewidth=0.6, label="Relaxed (r<=0.985, z>=4.0/2.0)")
    for i, (vp, vr) in enumerate(zip(pri, rel)):
        ax.text(i - w / 2, vp + 0.7, f"{vp:.1f}", ha="center", va="bottom", fontsize=6.6, color="#134e4a")
        ax.text(i + w / 2, vr + 0.7, f"{vr:.1f}", ha="center", va="bottom", fontsize=6.6, color="#0f766e")
    ax.set_xticks(xb)
    ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylim(60, 112)
    ax.set_ylabel("Built-in link recall (%)")
    ax.set_title("B. Kin-Free 8,470-Singleton OOF-SVD Recall Across 3,416 Links")
    ax.legend(frameon=False, fontsize=7.1, loc="upper center", ncol=2)

    # Panel C: Global vs Regional Local-Peer 4-way IBD across all 37 global positive hits
    ax = axes[1, 0]
    cat_style = {
        "xsite_exported": ("#1d4ed8", "o", "Cross-site exported (6)"),
        "wsite_58_60": ("#059669", "s", "Within-site Studies 58–60 (16)"),
        "wsite_older29": ("#7c3aed", "^", "Within-site older panels (10)"),
        "arm_only": ("#d97706", "D", "Arm-only caveat/legacy map (4)"),
        "collapsed": ("#dc2626", "X", "Local-peer collapse dropped (1)"),
    }
    arm_only_set = {
        ("I19117.AG", "I32779.TW"),
        ("MK5001.AG", "VS5001.AG"),
        ("I14618.AG", "I14620.AG"),
        ("I19323.AG", "R11536.SG"),
    }
    xsite_exp = {
        ("OST003.AG", "TGM009.AG"),
        ("ATS001.AG", "DA39.SG"),
        ("I19117.AG", "I25535.AG"),
        ("CGG_2_023678.SG", "CGG_2_023691.SG"),
        ("CGG_2_023691.SG", "CGG_2_023700.SG"),
        ("CGG_2_023691.SG", "CGG_2_023698.SG"),
    }
    seen_lbl = set()
    pts_for_annot = []
    for pk, gr in glob.items():
        gcm = float(gr.get("total_4way_cm") or 0.0)
        if gcm <= 0.0:
            continue
        lr = loc_by_pair.get(pk)
        lcm = float(lr.get("total_4way_cm") or 0.0) if lr else 0.0
        if lcm == 0.0:
            cat = "collapsed"
        elif pk in arm_only_set:
            cat = "arm_only"
        elif pk in xsite_exp:
            cat = "xsite_exported"
        elif gr["tier"] == "tierD1_wsite_58_60":
            cat = "wsite_58_60"
        else:
            cat = "wsite_older29"
        col, mk, lbl = cat_style[cat]
        ax.scatter(
            gcm, lcm, c=col, marker=mk, s=46 if cat in ("xsite_exported", "collapsed", "arm_only") else 32,
            alpha=0.9, edgecolors="#0f172a", linewidths=0.45,
            label=lbl if cat not in seen_lbl else None, zorder=4 if cat in ("xsite_exported", "collapsed") else 3,
        )
        seen_lbl.add(cat)
        pts_for_annot.append((pk, gcm, lcm))

    ax.plot([0, 820], [0, 820], linestyle="--", color="#94a3b8", linewidth=0.9, zorder=1)
    annots = {
        ("C3314.AG", "C3315.AG"): ("Caishichang", (-74, -14)),
        ("ARK-17.SG", "ARK-36.SG"): ("Árkus", (-52, 10)),
        ("PCA0051.SG", "PCA0059.SG"): ("Kowalewko", (-64, 12)),
        ("ATS001.AG", "DA39.SG"): ("Xiongnu 348 km", (38, -2)),
        ("CGG_2_023678.SG", "CGG_2_023691.SG"): ("Jura 023691", (-36, 68)),
        ("OST003.AG", "TGM009.AG"): ("Ostorf–Tangermünde (pure HG)", (68, 8)),
        ("I13833.AG.TW", "I13836.AG.TW"): ("Barç (0 cM collapse)", (84, -4)),
    }
    for pk, gcm, lcm in pts_for_annot:
        if pk in annots:
            txt, (dx, dy) = annots[pk]
            ax.annotate(txt, (gcm, lcm), xytext=(dx, dy), textcoords="offset points",
                        fontsize=6.9, arrowprops=dict(arrowstyle="->", color="#475569", lw=0.7))
    ax.set_xlim(-20, 830)
    ax.set_ylim(-45, 830)
    ax.set_xlabel("Global Stage-2 4-way IBD (cM)")
    ax.set_ylabel("Regional non-minus local-peer 4-way IBD (cM)")
    ax.set_title("C. Global vs. Regional Local-Peer 4-Way Audit (37 Hits)")
    ax.legend(frameon=False, fontsize=7.0, loc="upper left")

    # Panel D: Top unordered 152-history joint trio TV LL gains
    ax = axes[1, 1]
    trio_clean = [r for r in trio_rows if float(r["gain_over_single_pair"]) >= 10.0 and r["label"] != "Ostorf_TGM_ce_neo"]
    trio_clean.sort(key=lambda r: float(r["gain_over_single_pair"]))
    pretty = {
        "Arkus_17_29_36": "Árkus (ARK-17/29/36)",
        "Aesch_10_12_23": "Aesch (Aes10/12/23)",
        "Kowalewko_31_51_59": "Kowalewko (3 full sibs)",
        "Jura_023691_678_698": "Jura (023691/678/698)",
        "Murzikha2_11030_8448_8450": "Murzikha-2 (11030/8448/8450)",
        "Aesch_1_12_24": "Aesch (Aes1/12/24)",
        "Rakoczifalva_022_044_150": "Rákóczifalva (022/044/150)",
        "Murzikha2_8448_8450_8455": "Murzikha-2 (8448/8450/8455)",
        "Brandysek_7249_7271_7278": "Brandýsek (7249/7271/7278)",
        "Evdyk1_32851_32868_32871": "Evdyk-1 (32851/68/71)",
        "Arkus_17_36_50": "Árkus (ARK-17/36/50)",
        "Aesch_4_13_18": "Aesch (Aes4/13/18)",
        "Csokorgasse_022_035_039": "Csokorgasse (022/035/039)",
        "Sakhtysh2_12962_8437_NEO193": "Sakhtysh-2 (12962/8437/193)",
        "Ostorf_TGM_pure_whg": "Ostorf–Tangermünde (HG)",
        "Jura_023691_698_700": "Jura (023691/698/700)",
        "Maykop_MK5001_VIN001_VS5001": "Maykop (MK5001/VIN/VS)",
        "Maykop_ESY005_MK5001_VS5001": "Maykop (ESY005/MK5001/VS)",
        "Uralic_19117_25535_32779": "Uralic (19117/25535/32779)",
        "Jura_023691_678_700": "Jura (023691/678/700)",
    }
    trio_clean = trio_clean[-16:]
    y = np.arange(len(trio_clean))
    gains = [float(r["gain_over_single_pair"]) for r in trio_clean]
    tlabels = [pretty.get(r["label"], r["label"]) for r in trio_clean]
    colors = [
        "#1d4ed8" if any(k in r["label"] for k in ("Jura", "Ostorf", "Uralic", "Maykop")) else "#0f766e"
        for r in trio_clean
    ]
    ax.barh(y, gains, color=colors, edgecolor="#1e293b", linewidth=0.5, height=0.68)
    for yi, g in zip(y, gains):
        ax.text(g + 2.0, yi, f"+{g:.1f}", va="center", fontsize=6.9)
    ax.set_yticks(y)
    ax.set_yticklabels(tlabels, fontsize=7.0)
    ax.set_xlim(0, max(gains) * 1.17)
    ax.set_xlabel("Unordered 152-history trio TV LL gain over single-pair models")
    ax.set_title("D. Regional-Peer Joint Trio Resolution (Top 16 Trios)")

    fig.suptitle(
        "Study 61: Full 32-Panel Topology-Partitioned Global Network Sweep (11,510 Profiles, 66.15M Pairs)",
        fontsize=11.0, fontweight="bold", y=0.985,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.965])
    for ext in ("png", "pdf"):
        out_p = FIG / f"study61_network_sweep_32panel.{ext}"
        fig.savefig(out_p, dpi=220)
        print(f"Wrote {out_p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
