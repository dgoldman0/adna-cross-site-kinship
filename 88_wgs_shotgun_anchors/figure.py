#!/usr/bin/env python3
"""Generate publication-grade 4-panel Phase-0 summary figure for Study 88."""
from collections import defaultdict
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np

ROOT = Path(__file__).resolve().parent
OUT_DIR = ROOT / "outputs"
FIG_DIR = ROOT / "figures"

# Colorblind-safe Okabe-Ito inspired palette
C_NAVY = "#1F4E79"
C_TEAL = "#009E73"
C_ORANGE = "#D55E00"
C_BLUE = "#0072B2"
C_GOLD = "#E69F00"
C_PURPLE = "#7A5195"
C_GRAY = "#6B7280"
C_LGRAY = "#D1D5DB"


def load_tsv(name):
    with (OUT_DIR / name).open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def mean_by(rows, key_fn, val_fn):
    acc = defaultdict(list)
    for r in rows:
        k = key_fn(r)
        if k is not None:
            acc[k].append(val_fn(r))
    return {k: float(np.mean(v)) for k, v in acc.items()}


def build_figure():
    density = load_tsv("density_census.tsv")
    sens = load_tsv("sensitivity.tsv")
    person = load_tsv("person_benchmark.tsv")
    locus = load_tsv("locus_benchmark.tsv")
    decomp = load_tsv("sampling_and_decomp.tsv")
    spill = load_tsv("sister_spillover.tsv")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.2,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.2,
        "axes.edgecolor": "#374151",
        "axes.linewidth": 0.8,
        "xtick.color": "#1F2937",
        "ytick.color": "#1F2937",
        "legend.frameon": True,
        "legend.framealpha": 0.94,
        "legend.edgecolor": "#D1D5DB",
    })

    fig = plt.figure(figsize=(15.0, 10.8))
    outer = gridspec.GridSpec(
        2, 2, figure=fig,
        left=0.058, right=0.985, top=0.915, bottom=0.065,
        wspace=0.22, hspace=0.34,
    )

    fig.suptitle(
        "Study 88 (Phase 0): Dense WGS Anchors vs. 1240K Capture for Low-Coverage Shotgun Genomes",
        fontsize=13.0, fontweight="bold", y=0.972, color="#111827",
    )
    fig.text(
        0.5, 0.944,
        "1000 Genomes Phase 3 GRCh37 chr19–22 (352.90 cM; 5.60M SNPs; 698 valid 0.50 cM blocks; 6/6 controls passed; locked 0.50 cM TV-only 0.25x gate: NO_GO)",
        ha="center", va="center", fontsize=9.3, color="#4B5563",
    )

    # =========================================================================
    # PANEL A: Molecular-clock rare-allele density per single haplotype
    # =========================================================================
    ax_a = fig.add_subplot(outer[0, 0])
    d_lookup = {}
    for r in density:
        d_lookup[(r["regime"], r["mut_class"], float(r["af_bg_max"]), float(r["block_cm"]))] = r

    cats = [
        ("1240K\n0.5 cM TV", "cap", "TV_only", 0.5),
        ("WGS\n0.5 cM TV", "wgs", "TV_only", 0.5),
        ("WGS\n2.0 cM TV", "wgs", "TV_only", 2.0),
        ("WGS\n0.5 cM TV+TS", "wgs", "TV_plus_TS", 0.5),
        ("WGS\n2.0 cM TV+TS", "wgs", "TV_plus_TS", 2.0),
    ]
    regimes_a = [
        ("R1_FIN", "FIN (vs. EUR)", C_BLUE),
        ("R2_PEL", "PEL (vs. EUR+AFR)", C_TEAL),
        ("R3_EAS", "EAS (vs. EUR+AFR)", C_ORANGE),
    ]
    x = np.arange(len(cats))
    w = 0.25
    for idx, (reg, label, col) in enumerate(regimes_a):
        vals = []
        for _, mode, mc, bcm in cats:
            row = d_lookup[(reg, mc, 0.005, bcm)]
            v = float(row["cap_per_hap_mean"] if mode == "cap" else row["per_hap_mean"])
            vals.append(v)
        bars = ax_a.bar(x + (idx - 1) * w, vals, width=w * 0.92, color=col, label=label, zorder=3)
        for b, v in zip(bars, vals):
            txt = f"{v:.3f}" if v < 0.01 else (f"{v:.2f}" if v < 0.1 else (f"{v:.1f}" if v < 10 else f"{v:.0f}"))
            if 7.5 <= v <= 12.5:
                # Place inside top of bar so text never crosses the y=12 reference line
                ax_a.text(
                    b.get_x() + b.get_width() / 2.0, v * 0.80, txt,
                    ha="center", va="top", fontsize=7.2, color="white", fontweight="bold",
                )
            else:
                ax_a.text(
                    b.get_x() + b.get_width() / 2.0, v * 1.12, txt,
                    ha="center", va="bottom", fontsize=7.2, color="#1F2937",
                )

    ax_a.set_yscale("log")
    ax_a.set_ylim(0.002, 115)
    ax_a.axhline(12.0, color="#991B1B", ls="--", lw=1.1, zorder=2)
    ax_a.text(
        -0.38, 14.8,
        "~12 rare alleles/hap needed for >=40% P(>=2 minor reads) at 0.25x",
        fontsize=7.8, color="#991B1B", fontweight="bold",
    )
    ax_a.set_xticks(x)
    ax_a.set_xticklabels([c[0] for c in cats], fontsize=8.4)
    ax_a.set_ylabel("Mean outgroup-rare alleles per haplotype (log scale)")
    ax_a.set_title("A. Molecular-clock density ceiling (AF_bg <= 0.5%)", loc="left", pad=8)
    ax_a.grid(axis="y", which="major", ls=":", color=C_LGRAY, zorder=0)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.legend(loc="lower right", fontsize=8.0, ncol=1)

    # =========================================================================
    # PANEL B: Locus tract recall (<=5% FDR) across block width & mut class
    # Split cleanly into B1 (R3_Bot_g50) and B2 (R2_CLM_PUR)
    # =========================================================================
    gs_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0, 1], wspace=0.14)
    s_lookup = {}
    for r in sens:
        s_lookup[(r["regime"], r["setting"], r["depth"], r["noise"], r["method"])] = float(r["recall_fdr05"]) * 100.0

    b_conds = [
        ("0.5 cM TV\n0.25x", "0.50cM_TV_af0.5pct", "0.25x", "err_0.5%"),
        ("2.0 cM TV\n0.25x", "2.00cM_TV_af0.5pct", "0.25x", "err_0.5%"),
        ("2.0 cM\nTV+TS 0.25x*", "2.00cM_TVplusTS_af0.5pct", "0.25x", "err_0.5%"),
        ("2.0 cM\nTV+TS Mod.", "2.00cM_TVplusTS_af0.5pct", "modern_diploid", "clean"),
    ]
    b_methods = [
        ("1240K_Block_Hard2", "1240K Block", C_GRAY),
        ("WGS_SingleRareTV", "WGS Single", C_GOLD),
        ("WGS_Unphased_Hard2", "WGS Unphased", C_BLUE),
        ("WGS_Shared2_Hard2", "WGS Shared2", C_TEAL),
    ]
    xb = np.arange(len(b_conds))
    wb = 0.20

    b_panels = [
        ("R3_Bot_g50", "B. Locus recall: R3 Bot (g=50)", True),
        ("R2_CLM_PUR", "R2 CLM/PUR (K=8, <=5% FDR)", False),
    ]
    for p_idx, (reg_key, title_txt, is_left) in enumerate(b_panels):
        ax_b = fig.add_subplot(gs_b[0, p_idx])
        for m_idx, (m_key, m_lab, col) in enumerate(b_methods):
            vals = [s_lookup[(reg_key, st, dp, ns, m_key)] for _, st, dp, ns in b_conds]
            bars = ax_b.bar(xb + (m_idx - 1.5) * wb, vals, width=wb * 0.88, color=col, label=m_lab, zorder=3)
            for b, v in zip(bars, vals):
                if v >= 8.0 or (m_key == "WGS_SingleRareTV" and v == 0.0 and b.get_x() > 2.2):
                    lbl = f"{v:.0f}" if v >= 9.5 else f"{v:.1f}"
                    ax_b.text(
                        b.get_x() + b.get_width() / 2.0, v + 1.5, lbl,
                        ha="center", va="bottom", fontsize=6.7, color="#1F2937",
                    )
        ax_b.set_ylim(0, 105)
        ax_b.set_xticks(xb)
        ax_b.set_xticklabels([c[0] for c in b_conds], fontsize=7.5)
        ax_b.grid(axis="y", ls=":", color=C_LGRAY, zorder=0)
        ax_b.spines["top"].set_visible(False)
        ax_b.spines["right"].set_visible(False)
        if is_left:
            ax_b.set_ylabel("Locus tract recall at <=5% FDR (%)")
            ax_b.set_title(title_txt, loc="left", pad=8, fontsize=9.8)
            ax_b.legend(loc="upper left", fontsize=7.3, ncol=2, columnspacing=0.7)
        else:
            ax_b.set_yticklabels([])
            ax_b.set_title(title_txt, loc="left", pad=8, fontsize=9.4, fontweight="semibold")
            ax_b.text(
                0.98, 0.97, "*TV+TS requires\nUDG=plus or modern",
                transform=ax_b.transAxes, ha="right", va="top",
                fontsize=7.2, color="#4B5563",
                bbox=dict(boxstyle="round,pad=0.25", fc="#F9FAFB", ec=C_LGRAY),
            )

    # =========================================================================
    # PANEL C: Person-level TPR@5%FPR at 0.25x err_0.5% (chr19-22, 0.5 cM TV)
    # + Sister spillover inset/sub-panel on the right
    # =========================================================================
    gs_c = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1, 0], width_ratios=[1.65, 1.0], wspace=0.24)
    ax_c1 = fig.add_subplot(gs_c[0, 0])

    p_mean = mean_by(
        [r for r in person if r["depth"] == "0.25x" and r["noise"] == "err_0.5%"],
        lambda r: (r["regime"], r["target_pop"], r["k"], r["method"]),
        lambda r: float(r["tpr_fpr05"]) * 100.0,
    )
    c_pops = [
        ("R1_FIN", "FIN", "FIN"),
        ("R2_PEL", "CLM_PUR", "CLM/PUR"),
        ("R3_Bottlenecked_Founder", "g50", "R3 Bot\n(g=50)"),
        ("R3_Diffuse_EAS", "g50", "R3 Diff\n(g=50)"),
    ]
    c_methods = [
        ("1240K_Block_Hard2", "8", "1240K Block", C_GRAY),
        ("1240K_CommonTV_Global", "16", "1240K Common", C_PURPLE),
        ("WGS_Unphased_Hard2", "8", "WGS Unphased", C_BLUE),
        ("WGS_SingleRareTV", "8", "WGS Single", C_GOLD),
    ]
    xc = np.arange(len(c_pops))
    wc = 0.20
    for m_idx, (m_key, k_str, m_lab, col) in enumerate(c_methods):
        xs_plot, vs_plot = [], []
        for p_i, (rg, tp, _) in enumerate(c_pops):
            key = (rg, tp, k_str, m_key)
            if key in p_mean:
                xs_plot.append(p_i + (m_idx - 1.5) * wc)
                vs_plot.append(p_mean[key])
        bars = ax_c1.bar(xs_plot, vs_plot, width=wc * 0.86, color=col, label=m_lab, zorder=3)
        for b, v in zip(bars, vs_plot):
            dy = 2.6 if (m_key == "WGS_SingleRareTV" and v > 98) else 1.5
            ax_c1.text(
                b.get_x() + b.get_width() / 2.0, v + dy, f"{v:.0f}",
                ha="center", va="bottom", fontsize=6.7, color="#1F2937",
            )
    ax_c1.axhline(25.0, color="#065F46", ls="--", lw=1.0, zorder=2)
    ax_c1.text(
        1.92, 27.5, "G3 gate >=25%",
        ha="center", va="bottom", fontsize=7.2, color="#065F46", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#A7F3D0", alpha=0.95),
        zorder=4,
    )
    ax_c1.set_ylim(0, 118)
    ax_c1.set_xticks(xc)
    ax_c1.set_xticklabels([c[2] for c in c_pops], fontsize=8.3)
    ax_c1.set_ylabel("Person TPR at <=5% FPR (%)")
    ax_c1.set_title("C. Person screening (0.25x, 0.5 cM TV, chr19–22)", loc="left", pad=8, fontsize=9.8)
    ax_c1.grid(axis="y", ls=":", color=C_LGRAY, zorder=0)
    ax_c1.spines["top"].set_visible(False)
    ax_c1.spines["right"].set_visible(False)
    ax_c1.legend(loc="upper left", fontsize=7.1, ncol=2, columnspacing=0.6)

    # C2: Sister spillover (PEL anchors -> CHB FPR vs CLM/PUR TPR at 0.25x err_0.5%, draw 0)
    ax_c2 = fig.add_subplot(gs_c[0, 1])
    sp_d0 = {
        (r["bg_filter"], r["method"]): (float(r["chb_sister_fpr"]) * 100.0, float(r["clm_pur_tpr"]) * 100.0)
        for r in spill if r["draw"] == "0" and r["depth"] == "0.25x" and r["noise"] == "err_0.5%"
    }
    sp_groups = [
        ("EUR+AFR\noutgroup", "EUR_AFR"),
        ("EUR+AFR\n+EAS", "EUR_AFR_EAS"),
    ]
    xs = np.arange(len(sp_groups))
    ws = 0.20
    sp_series = [
        ("CHB FPR (Unph)", "WGS_Unphased_Hard2", 0, "#DC2626"),
        ("CHB FPR (Sh2)", "WGS_Shared2_Hard2", 0, "#F97316"),
        ("CLM/PUR TPR (Unph)", "WGS_Unphased_Hard2", 1, C_BLUE),
        ("CLM/PUR TPR (Sh2)", "WGS_Shared2_Hard2", 1, C_TEAL),
    ]
    for s_idx, (lab, meth, col_i, col) in enumerate(sp_series):
        vals = [sp_d0[(bg, meth)][col_i] for _, bg in sp_groups]
        bars = ax_c2.bar(xs + (s_idx - 1.5) * ws, vals, width=ws * 0.88, color=col, label=lab, zorder=3)
        for b, v in zip(bars, vals):
            ax_c2.text(
                b.get_x() + b.get_width() / 2.0, v + 1.8, f"{v:.0f}",
                ha="center", va="bottom", fontsize=7.0, color="#1F2937",
            )
    ax_c2.set_ylim(0, 126)
    ax_c2.set_xticks(xs)
    ax_c2.set_xticklabels([g[0] for g in sp_groups], fontsize=8.0)
    ax_c2.set_ylabel("Rate at 0.25x err_0.5% (%)")
    ax_c2.set_title("PEL -> CHB spillover", loc="left", pad=8, fontsize=9.5, fontweight="semibold")
    ax_c2.grid(axis="y", ls=":", color=C_LGRAY, zorder=0)
    ax_c2.spines["top"].set_visible(False)
    ax_c2.spines["right"].set_visible(False)
    ax_c2.legend(loc="upper right", fontsize=6.9, ncol=1)

    # =========================================================================
    # PANEL D: Anchor sampling ceiling (K=1..16) & bottleneck vs diffuse contrast
    # =========================================================================
    ax_d = fig.add_subplot(outer[1, 1])
    ks = [1, 2, 4, 8, 16]
    xk = np.arange(len(ks))

    # R2_PEL IBD coverage vs K (mean across draws 0-1)
    ibd_amr = mean_by(
        [r for r in decomp if r["regime"] == "R2_PEL" and r["stratum"] == "ADMIX_AMR_modern_diploid_clean"],
        lambda r: int(r["k"]),
        lambda r: float(r["frac_blocks_ibd05"]) * 100.0,
    )
    ibd_ctrl = mean_by(
        [r for r in decomp if r["regime"] == "R2_PEL" and r["stratum"] == "ADMIX_AMR_modern_diploid_clean"],
        lambda r: int(r["k"]),
        lambda r: float(r["ctrl_frac_blocks_ibd05"]) * 100.0,
    )

    # Modern diploid clean 0.50 cM TV-only locus recall vs K
    l_k = mean_by(
        [r for r in locus if r["depth"] == "modern_diploid" and r["noise"] == "clean"],
        lambda r: (r["regime"], r["target_pop"], r["method"], int(r["k"])),
        lambda r: float(r["recall_fdr05"]) * 100.0,
    )

    ax_d.plot(
        xk, [ibd_amr[k] for k in ks],
        marker="s", ms=6, lw=2.1, color=C_NAVY, ls="-",
        label="R2_PEL >=0.5 cM anchor-IBD coverage (AMR blocks)",
    )
    ax_d.plot(
        xk, [ibd_ctrl[k] for k in ks],
        marker="^", ms=5, lw=1.5, color=C_GRAY, ls="--",
        label="R2_PEL >=0.5 cM anchor-IBD overlap (EUR controls)",
    )
    ax_d.plot(
        xk, [l_k[("R3_Bottlenecked_Founder", "g50", "WGS_Unphased_Hard2", k)] for k in ks],
        marker="o", ms=6, lw=2.1, color=C_ORANGE, ls="-",
        label="R3 Bottlenecked (g=50) recall@5%FDR (0.5 cM TV, modern)",
    )
    ax_d.plot(
        xk, [l_k[("R2_PEL", "CLM_PUR", "WGS_Unphased_Hard2", k)] for k in ks],
        marker="D", ms=5.5, lw=1.9, color=C_TEAL, ls="-",
        label="R2 Real CLM/PUR recall@5%FDR (0.5 cM TV, modern)",
    )
    ax_d.plot(
        xk, [l_k[("R3_Diffuse_EAS", "g50", "WGS_Unphased_Hard2", k)] for k in ks],
        marker="v", ms=5.5, lw=1.8, color="#B91C1C", ls=":",
        label="R3 Diffuse EAS (g=50) recall@5%FDR (0.5 cM TV, modern)",
    )

    # Annotate endpoints cleanly
    for y_val, col, dy in [
        (ibd_amr[16], C_NAVY, 2.8),
        (l_k[("R3_Bottlenecked_Founder", "g50", "WGS_Unphased_Hard2", 16)], C_ORANGE, 2.5),
        (ibd_ctrl[16], C_GRAY, 2.2),
        (l_k[("R2_PEL", "CLM_PUR", "WGS_Unphased_Hard2", 16)], C_TEAL, -4.5),
        (l_k[("R3_Diffuse_EAS", "g50", "WGS_Unphased_Hard2", 16)], "#B91C1C", 2.2),
    ]:
        ax_d.text(4.06, y_val + dy * 0.4, f"{y_val:.1f}%", fontsize=7.6, color=col, fontweight="bold", va="center")

    ax_d.set_xlim(-0.2, 4.48)
    ax_d.set_ylim(-2, 88)
    ax_d.set_xticks(xk)
    ax_d.set_xticklabels([f"K={k}" for k in ks], fontsize=8.8)
    ax_d.set_xlabel("Number of deep WGS anchor individuals (K)")
    ax_d.set_ylabel("IBD block coverage or locus recall (%)")
    ax_d.set_title("D. Anchor sampling ceiling & founder-bottleneck contrast", loc="left", pad=8)
    ax_d.grid(True, ls=":", color=C_LGRAY, zorder=0)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    ax_d.legend(loc="upper left", fontsize=7.5)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / "wgs_anchors_phase0.png"
    pdf_path = FIG_DIR / "wgs_anchors_phase0.pdf"
    fig.savefig(png_path, dpi=220)
    fig.savefig(pdf_path)
    plt.close(fig)
    print(f"Wrote {png_path} and {pdf_path}")


if __name__ == "__main__":
    build_figure()
