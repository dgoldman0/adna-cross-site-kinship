#!/usr/bin/env python3
"""Generate publication-quality summary figure for Study 49 (49_network_sweep_22panel)."""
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


def load_tsv(name: str) -> list[dict[str, str]]:
    with (OUT / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    val = load_tsv("cross_panel_validated.tsv")
    gs = load_tsv("graph_summary.tsv")[0]
    cal = load_tsv("control_calibration.tsv")[0]
    pcounts = load_tsv("lineage_panel_counts.tsv")
    sb_rows = load_tsv("sb604_top_cross_panel.tsv")

    fig = plt.figure(figsize=(15.4, 9.0), dpi=200)
    gs_grid = fig.add_gridspec(2, 2, height_ratios=[1.18, 1.0], width_ratios=[1.05, 1.05], hspace=0.40, wspace=0.46)

    # Panel A: Collection scaling across sweeps (Study 27 -> Study 46 -> Study 49)
    ax_a = fig.add_subplot(gs_grid[0, 0])
    stages = ["Study 27\n(5 panels)", "Study 46\n(19 panels)", "Study 49\n(22 panels)"]
    people_vals = [837, 6088, int(gs["historical_people"])]
    aadr_pairs_m = [0.35, 17.39, int(cal["total_pairs"]) / 1e6]
    x = np.arange(len(stages))
    w = 0.36
    b1 = ax_a.bar(x - w / 2, [v / 1000.0 for v in people_vals], width=w, color="#2b5c8f", label="Historical profiles (thousands)")
    b2 = ax_a.bar(x + w / 2, aadr_pairs_m, width=w, color="#d97a2b", label="AADR 2M pairs scanned (millions)")
    for rect, raw in zip(b1, people_vals):
        ax_a.text(rect.get_x() + rect.get_width() / 2, rect.get_height() + 0.35, f"{raw:,}", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#2b5c8f")
    for rect, raw in zip(b2, aadr_pairs_m):
        ax_a.text(rect.get_x() + rect.get_width() / 2, rect.get_height() + 0.35, f"{raw:.2f}M", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#b85d12")
    ax_a.set_xticks(x)
    ax_a.set_xticklabels(stages)
    ax_a.set_ylim(0, 26.5)
    ax_a.set_ylabel("Scale (thousands / millions)")
    ax_a.set_title("A. Network Sweep Scaling & Built-in Control Calibration")
    ax_a.legend(loc="upper left", frameon=False, fontsize=8.3)
    ax_a.text(
        0.02, 0.78,
        f"Cross-panel dups: 0 / {int(cal['total_pairs']):,}\n"
        f"Control recovery: {cal['recovered_r96_z5_ztv25']} / {cal['within_panel_links_scorable']}\n"
        f"Exact <=180 yr: {int(gs['xpanel_180yr_exact_Y'])+int(gs['xpanel_180yr_exact_mt']):,} ({gs['xpanel_180yr_exact_new_panel']} new)",
        transform=ax_a.transAxes, fontsize=7.9, va="top",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#f4f7fb", edgecolor="#c7d5e5"),
    )

    # Panel B: Stage-2 nearest-30-peer Genetic Kinship LLR (All SNPs vs Transversions) across all 51 audited leads
    ax_b = fig.add_subplot(gs_grid[0, 1])
    cat_styles = {
        "new_steppe_seam": ("#c0392b", "D", 72, "New Steppe x KZ seam bridges (3)"),
        "new_uralic_diachronic": ("#8e44ad", "s", 68, "New Uralic diachronic IBD (I33844 x I19121)"),
        "study46_steppe": ("#1f78b4", "^", 68, "Study 46 Steppe bridges replicated (4)"),
        "prior_seam": ("#2e8b57", "o", 42, "Prior split-panel seams (11)"),
        "rejected_new": ("#e67e22", "X", 55, "Rejected new-panel / SB604 leads (15)"),
        "rejected_prior": ("#95a5a6", "o", 30, "Rejected prior-panel leads (17)"),
    }
    by_cat: dict[str, list[tuple[float, float, dict[str, str]]]] = {k: [] for k in cat_styles}
    for r in val:
        x_v = max(0.0, float(r["gk_all_llr"]))
        y_v = max(0.0, float(r["gk_tv_llr"]))
        pair_s = {r["a"], r["b"]}
        is_new = r["involves_new_panel"] == "1"
        zn = int(r["zero_null_tracts"])
        if pair_s in ({"BSB002.AG", "MJ-56.SG"}, {"BRE024.AG", "I0562.AG"}, {"BRE025.AG", "I0563.AG"}):
            cat = "new_steppe_seam"
        elif pair_s == {"I19121.AG", "I33844.TW"}:
            cat = "new_uralic_diachronic"
        elif pair_s in ({"C2042.AG", "I6263.AG"}, {"AKB001.AG", "C4255.AG.SG"}, {"C4255.AG.SG", "NUR002.AG"}, {"C4255.AG.SG", "KSH001.AG"}):
            cat = "study46_steppe"
        elif is_new:
            cat = "rejected_new"
        elif zn > 0 and pair_s != {"C4255.AG.SG", "KSH003.AG"}:
            cat = "prior_seam"
        else:
            cat = "rejected_prior"
        by_cat[cat].append((np.log10(x_v + 1.0), np.log10(y_v + 1.0), r))

    for cat, (col, mk, sz, lbl) in cat_styles.items():
        pts = by_cat[cat]
        if not pts:
            continue
        ax_b.scatter([p[0] for p in pts], [p[1] for p in pts], c=col, marker=mk, s=sz, label=lbl, alpha=0.88, edgecolors="white", linewidths=0.5, zorder=4 if "new" in cat or "study46" in cat else 2)

    # Annotate key biological cross-panel pairs cleanly without overlap
    annots = [
        ("BRE024.AG", "I0562.AG", "BRE024 x I0562\n(Berel, 2nd deg)", (-98, 22)),
        ("BRE025.AG", "I0563.AG", "BRE025 x I0563\n(Berel, 3rd deg)", (16, -6)),
        ("BSB002.AG", "MJ-56.SG", "BSB002 x MJ-56\n(160 km, 2nd deg)", (14, -30)),
        ("C2042.AG", "I6263.AG", "C2042 x I6263\n(302 km, Altai)", (-44, 36)),
        ("AKB001.AG", "C4255.AG.SG", "AKB001 x C4255\n(735 km)", (-108, 36)),
        ("I19121.AG", "I33844.TW", "I33844 x I19121\n(Uralic ~600 yr)", (-88, 6)),
        ("LP123_8.TW", "SB604.SG", "SB604 top\n(unrelated)", (-66, 16)),
    ]
    for a_id, b_id, text, offset in annots:
        for pts in by_cat.values():
            for lx, ly, r in pts:
                if {r["a"], r["b"]} == {a_id, b_id}:
                    ax_b.annotate(
                        text, xy=(lx, ly), xytext=offset, textcoords="offset points",
                        fontsize=7.5, fontweight="bold" if "unrelated" not in text else "normal",
                        arrowprops=dict(arrowstyle="-", color="#555555", lw=0.7),
                    )
                    break

    ax_b.axhline(np.log10(11.0), color="#bbbbbb", ls="--", lw=0.8)
    ax_b.axvline(np.log10(16.0), color="#bbbbbb", ls="--", lw=0.8)
    ax_b.set_xlabel(r"$\log_{10}(\mathrm{Genetic\ Kinship\ all\text{-}SNP\ LLR} + 1)$")
    ax_b.set_ylabel(r"$\log_{10}(\mathrm{Genetic\ Kinship\ transversion\ LLR} + 1)$")
    ax_b.set_title("B. Stage-2 Nearest-30-Peer Validation (51 Audited Cross-Panel Leads)")
    ax_b.set_xlim(-0.15, 3.45)
    ax_b.set_ylim(-0.12, 3.05)
    ax_b.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94, fontsize=7.4)

    # Panel C: New-panel exact <=180 yr cross-panel lineage contacts (top 10 panel pairs involving new panels)
    ax_c = fig.add_subplot(gs_grid[1, 0])
    new_names = {"maghreb_canaries", "nubia_kulubnarti", "steppe_altai"}
    new_pc = [
        r for r in pcounts
        if any(p in new_names for p in r["panels_1"].split(",") + r["panels_2"].split(","))
    ][:10]
    labels_c = [f"{r['panels_1']} x {r['panels_2']}" for r in new_pc][::-1]
    y_vals = [int(r["exact_Y"]) for r in new_pc][::-1]
    mt_vals = [int(r["exact_mt"]) for r in new_pc][::-1]
    yc = np.arange(len(labels_c))
    ax_c.barh(yc, y_vals, color="#2b5c8f", label="Exact Y (<=180 yr)")
    ax_c.barh(yc, mt_vals, left=y_vals, color="#6baed6", label="Exact mtDNA (<=180 yr)")
    for i, (yv, mv) in enumerate(zip(y_vals, mt_vals)):
        ax_c.text(yv + mv + 2.5, i, str(yv + mv), va="center", fontsize=8.2)
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels(labels_c, fontsize=8.0)
    ax_c.set_xlim(0, max(y + m for y, m in zip(y_vals, mt_vals)) * 1.18)
    ax_c.set_xlabel("Exact <=180 yr cross-panel matches")
    ax_c.set_title("C. Top Cross-Panel Exact Lineage Contacts for Added Panels")
    ax_c.legend(loc="center right", frameon=True, facecolor="white", framealpha=0.9, fontsize=8.0)

    # Panel D: Focused summary of the 19 new-panel & SB604.SG audited leads (0/135-null tracts & nearest-30 gmed)
    ax_d = fig.add_subplot(gs_grid[1, 1])
    new_val = [r for r in val if r["involves_new_panel"] == "1"]
    # Show top 10 new-panel leads by GK TV LLR (plus SB604 top and maghreb top)
    focus_ids = [
        ("BRE025.AG", "I0563.AG", "BRE025 x I0563\n(Berel seam, 3rd deg)"),
        ("BRE024.AG", "I0562.AG", "BRE024 x I0562\n(Berel seam, 2nd deg)"),
        ("BSB002.AG", "MJ-56.SG", "BSB002 x MJ-56\n(KZ-RU 160 km, 2nd deg)"),
        ("I19121.AG", "I33844.TW", "I33844 x I19121\n(Ipkul-Uelgi ~600 yr)"),
        ("BB2010.SG", "GD2-4.AG", "BB2010 x GD2-4\n(Dulan-MN bg)"),
        ("I19115.AG", "I33844.TW", "I33844 x I19115\n(Ipkul-Uelgi bg)"),
        ("LP123_8.TW", "SB604.SG", "SB604 x LP123_8\n(Norwich-PT bg)"),
        ("CGG_2_021458.SG", "CGG_2_021460.SG", "CGG_021458 x 021460\n(Steppe-Carp bg)"),
        ("KEB.4.WGC.SG", "PCA0034.SG", "KEB.4 x PCA0034\n(Maghreb-PL 3.5ky)"),
    ]
    d_lbls, d_gktv, d_zn, d_cols = [], [], [], []
    for a_id, b_id, lbl in focus_ids:
        match = next((r for r in new_val if {r["a"], r["b"]} == {a_id, b_id}), None)
        if not match:
            continue
        d_lbls.append(lbl)
        d_gktv.append(float(match["gk_tv_llr"]))
        d_zn.append(int(match["zero_null_tracts"]))
        if int(match["zero_null_tracts"]) >= 8:
            d_cols.append("#c0392b")
        elif int(match["zero_null_tracts"]) >= 1:
            d_cols.append("#8e44ad")
        else:
            d_cols.append("#b0bec5")
    yd = np.arange(len(d_lbls))[::-1]
    ax_d.barh(yd, d_gktv, color=d_cols)
    for y_pos, val_tv, zn in zip(yd, d_gktv, d_zn):
        noun = "tract" if zn == 1 else "tracts"
        ax_d.text(val_tv + 1.5, y_pos, f"TV LLR={val_tv:.1f} | {zn} zero-null {noun}", va="center", fontsize=7.8)
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels(d_lbls, fontsize=7.9)
    ax_d.set_xlim(0, max(d_gktv) * 1.48)
    ax_d.set_xlabel("Genetic Kinship transversion LLR (nearest-30 peers)")
    ax_d.set_title("D. New-Panel & SB604.SG Stage-2 Audit Outcomes")

    fig.suptitle(
        "Study 49 — Full 22-Panel Cross-Panel Network Scan (6,463 Profiles; 19.67M AADR 2M Pairs; Release d9ddd37c)",
        fontsize=12.5, fontweight="bold", y=0.98,
    )
    fig.savefig(FIG / "study49_network_sweep_22panel.png", bbox_inches="tight")
    fig.savefig(FIG / "study49_network_sweep_22panel.pdf", bbox_inches="tight")
    plt.close(fig)
    print("Wrote figures/study49_network_sweep_22panel.{png,pdf}")


if __name__ == "__main__":
    main()
