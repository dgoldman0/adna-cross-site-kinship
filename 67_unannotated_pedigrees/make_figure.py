#!/usr/bin/env python3
"""Study 67 — Build 4-Panel Summary Figure (`figures/study67_unannotated_pedigrees.{png,pdf}`)."""
from __future__ import annotations

from collections import Counter, defaultdict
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
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> int:
    FIG.mkdir(parents=True, exist_ok=True)
    scored = read_tsv(OUT / "study67_all_scored_first_degree.tsv")
    pcs = read_tsv(OUT / "study67_verified_pc_disposition.tsv")
    roh = read_tsv(OUT / "phase3_global41_roh_masked_review.tsv")
    g41 = read_tsv(OUT / "phase2_global41_first_degree.tsv")
    qrows = read_tsv(OUT / "candidate_queue.tsv")
    qmap = {(r["pair_a"], r["pair_b"]): r for r in qrows}

    # Study 66 directed PC panel counts for side-by-side comparison
    s66_path = HERE.parent / "66_historical_metadata_and_pedigrees" / "outputs" / "module_a1_final_disposition.tsv"
    s66_prom = Counter()
    if s66_path.is_file():
        for r in read_tsv(s66_path):
            if r["phase3_action"] == "PROMOTE_DIRECTED_PC":
                s66_prom[r["primary_panel"]] += 1

    s67_prom = Counter()
    for r in pcs:
        if r["phase5_action"] == "PROMOTE_DIRECTED_PC":
            s67_prom[r["panel_a"]] += 1

    plt.rcParams.update({
        "font.size": 8.5,
        "axes.titlesize": 9.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.facecolor": "white",
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.6), dpi=220)
    plt.subplots_adjust(left=0.075, right=0.975, top=0.915, bottom=0.085, wspace=0.28, hspace=0.35)

    # ------------------------------------------------------------------
    # Panel A: Autosomal First-Degree Separation + hapROH Masking Flips
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    cat_style = [
        ("NON_PC_DEG2_OR_DISTANT", "#9aa5b1", "2nd-deg / distant (n=607)", 10, 0.35),
        ("ENDOGAMOUS_2ND_OR_3Q_SIB", "#f59e0b", "Endogamous 2nd / 3/4 sib (n=46)", 18, 0.75),
        ("VERIFIED_FULL_SIB", "#2563eb", "Verified full sibs (n=481)", 14, 0.55),
        ("VERIFIED_PC_GLOBAL_STRONG", "#059669", "Verified parent-child (n=433)", 16, 0.65),
    ]
    for cls, col, lbl, sz, alp in cat_style:
        xs, ys = [], []
        for r in scored:
            if r["autosomal_class"] == cls and r["all_delta"] != "" and r["all_mean_p2"] != "":
                xs.append(np.clip(float(r["all_delta"]), -95, 280))
                ys.append(float(r["all_mean_p2"]))
        ax.scatter(xs, ys, s=sz, c=col, alpha=alp, edgecolors="none", label=lbl, zorder=2)

    # Overlay 9 hapROH flips (original -> masked arrows)
    flips = [r for r in roh if r["masked_verdict"] == "PC_SUPPORTED_STRONG_BOTH" and r["original_verdict"] != "PC_SUPPORTED_STRONG_BOTH"]
    for k, r in enumerate(flips):
        x0, y0 = np.clip(float(r["original_all_delta"]), -95, 280), float(r["original_all_mean_p2"])
        x1, y1 = np.clip(float(r["masked_all_delta"]), -95, 280), float(r["masked_all_mean_p2"])
        ax.annotate(
            "", xy=(x1, y1), xytext=(x0, y0),
            arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.25, alpha=0.85),
            zorder=4,
        )
        ax.scatter([x1], [y1], s=28, c="#dc2626", marker="D", zorder=5,
                   label="hapROH --roh PC flip (n=9)" if k == 0 else None)

    ax.axvline(-2.3, color="#059669", ls="--", lw=0.9, alpha=0.7)
    ax.axvline(10.0, color="#2563eb", ls="--", lw=0.9, alpha=0.7)
    ax.axhline(0.15, color="#2563eb", ls=":", lw=0.9, alpha=0.7)
    ax.set_xlim(-98, 285)
    ax.set_ylim(-0.01, 0.42)
    ax.set_xlabel("All-SNP first-degree log-likelihood delta (clipped at [-95, 280])")
    ax.set_ylabel("Mean sibling-model posterior P(IBD2)")
    ax.set_title("A. Global First-Degree Separation & hapROH Masking Flips")
    ax.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.9)

    # ------------------------------------------------------------------
    # Panel B: Expansion of Strict Tier-1 Directed PC Arms by Panel
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    all_panels = sorted(
        set(s66_prom) | set(s67_prom),
        key=lambda p: (-(s67_prom[p]), -(s66_prom[p] + s67_prom[p])),
    )
    # Show top 14 panels by Study 67 gain (grouping remaining into 'Other panels')
    top_p = all_panels[:13]
    rest_s66 = sum(s66_prom[p] for p in all_panels[13:])
    rest_s67 = sum(s67_prom[p] for p in all_panels[13:])
    labels = [p.replace("_", " ") for p in top_p] + [f"Other {len(all_panels)-13} panels"]
    v66 = [s66_prom[p] for p in top_p] + [rest_s66]
    v67 = [s67_prom[p] for p in top_p] + [rest_s67]

    y = np.arange(len(labels))[::-1]
    ax.barh(y, v66, height=0.68, color="#94a3b8", label=f"Study 66 AADR audit (n={sum(s66_prom.values())})")
    ax.barh(y, v67, left=v66, height=0.68, color="#0d9488", label=f"Study 67 new directed (n={sum(s67_prom.values())})")
    for yi, a66, a67 in zip(y, v66, v67):
        if a67 > 0:
            ax.text(a66 + a67 + 2.5, yi, f"+{a67}", va="center", ha="left", fontsize=7.4, color="#0f766e", fontweight="bold")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.5)
    ax.set_xlim(0, max(a + b for a, b in zip(v66, v67)) * 1.16)
    ax.set_xlabel("Strict Tier-1 directed parent-child arms")
    ax.set_title("B. Directed Pedigree Expansion Across Atlas Panels")
    ax.legend(loc="lower right", fontsize=7.5, frameon=True, framealpha=0.9)

    # ------------------------------------------------------------------
    # Panel C: Full-Sibling mtDNA Conflict Rate by Publication
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    pub_counts: dict[str, list[int]] = defaultdict(lambda: [0, 0])  # [tot, conflicts]
    for r in g41:
        if r["queue_category"].startswith("CALIB_"):
            continue
        if r["autosomal_verdict"] != "SIBLINGS_SUPPORTED_WITH_IBD2":
            continue
        p2a, p2t = float(r["all_mean_p2"]), float(r["tv_mean_p2"])
        adja, adjt = float(r["adj_ratio_all"]), float(r["adj_ratio_tv"])
        if p2a >= 0.15 and p2t >= 0.15 and min(adja, adjt) <= 0.80:
            q = qmap[(r["pair_a"], r["pair_b"])]
            if q["mt_compat"] != "missing":
                pub_counts[q["pub_a"]][0] += 1
                if q["mt_compat"] == "conflict":
                    pub_counts[q["pub_a"]][1] += 1

    bar_items = [
        ("Gretzinger 2025\n(Poseidon\nSlavic)", pub_counts["GretzingerNature2025"][1], pub_counts["GretzingerNature2025"][0], "#dc2626"),
        ("Wang 2025\n(AADR Vienna\nBasin)", pub_counts["WangHofmanováNature2025"][1], pub_counts["WangHofmanováNature2025"][0], "#ea580c"),
        ("Gnecchi-R. 2024\n(AADR Hungary\nAvar)", pub_counts["Gnecchi-RusconeHofmanováNature2024"][1], pub_counts["Gnecchi-RusconeHofmanováNature2024"][0], "#2563eb"),
        ("Blöcher 2023\n(AADR\nNepluyevsky)", pub_counts["BlöcherBurgerPNAS2023"][1], pub_counts["BlöcherBurgerPNAS2023"][0], "#2563eb"),
        ("All other 35+\nstudies\ncombined",
         sum(v[1] for k, v in pub_counts.items() if k not in ("GretzingerNature2025", "WangHofmanováNature2025", "Gnecchi-RusconeHofmanováNature2024", "BlöcherBurgerPNAS2023")),
         sum(v[0] for k, v in pub_counts.items() if k not in ("GretzingerNature2025", "WangHofmanováNature2025", "Gnecchi-RusconeHofmanováNature2024", "BlöcherBurgerPNAS2023")),
         "#059669"),
    ]
    x = np.arange(len(bar_items))
    rates = [100.0 * c / max(n, 1) for _, c, n, _ in bar_items]
    cols = [col for _, _, _, col in bar_items]
    bars = ax.bar(x, rates, width=0.58, color=cols, alpha=0.88)
    for xi, (_, c, n, _), rt in zip(x, bar_items, rates):
        ax.text(xi, rt + 0.6, f"{c}/{n}\n({rt:.1f}%)", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels([b[0] for b in bar_items], fontsize=7.2)
    ax.set_ylim(0, 23.0)
    ax.set_ylabel("Strict full-sibling mtDNA conflict rate (%)")
    ax.set_title("C. Upstream Archive mtDNA Corruption Benchmark")

    # ------------------------------------------------------------------
    # Panel D: Top Newly Reconstructed Non-Carpathian Cemeteries
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    cem_rows = read_tsv(OUT / "study67_cemetery_summary.tsv")
    non_carp = [
        r for r in cem_rows
        if r["primary_panel"] != "carpathian_migration"
        and "Leobersdorf" not in r["site"]
        and "Mödling" not in r["site"]
        and int(r["n_promoted_directed_pc"]) >= 2
    ][:12]
    clabs = []
    for r in non_carp:
        s = r["site"].split("(")[0].strip()
        if len(s) > 22:
            s = s[:21] + "…"
        clabs.append(f"{s} ({r['country']})")
    d_pc = [int(r["n_promoted_directed_pc"]) for r in non_carp]
    u_pc = [int(r["n_unoriented_pc"]) for r in non_carp]
    f_sb = [int(r["n_verified_full_sibs"]) for r in non_carp]
    yc = np.arange(len(clabs))[::-1]
    ax.barh(yc, d_pc, height=0.65, color="#0d9488", label="New directed PC edges")
    ax.barh(yc, u_pc, left=d_pc, height=0.65, color="#cbd5e1", label="Verified undirected PC")
    ax.barh(yc, f_sb, left=[a + b for a, b in zip(d_pc, u_pc)], height=0.65, color="#3b82f6", alpha=0.85, label="Verified full-sib pairs")
    for yi, a, b, c in zip(yc, d_pc, u_pc, f_sb):
        ax.text(a + b + c + 1.0, yi, f"{a} dir / {c} sib", va="center", ha="left", fontsize=7.2)
    ax.set_yticks(yc)
    ax.set_yticklabels(clabs, fontsize=7.5)
    ax.set_xlim(0, max(a + b + c for a, b, c in zip(d_pc, u_pc, f_sb)) * 1.24)
    ax.set_xlabel("Reconstructed first-degree relationships (pairs)")
    ax.set_title("D. Top Reconstructed Poseidon, Global & Track B Cemeteries")
    ax.legend(loc="lower right", fontsize=7.3, frameon=True, framealpha=0.9)

    fig.suptitle(
        "Study 67 — Atlas-Wide Unannotated First-Degree Pedigree Reconstruction (43 Panels, 1,831 Scored Pairs)",
        fontsize=12.0, fontweight="bold", y=0.968,
    )
    for ext in ("png", "pdf"):
        out_p = FIG / f"study67_unannotated_pedigrees.{ext}"
        fig.savefig(out_p, dpi=220)
    print("Wrote figures/study67_unannotated_pedigrees.{png,pdf}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
