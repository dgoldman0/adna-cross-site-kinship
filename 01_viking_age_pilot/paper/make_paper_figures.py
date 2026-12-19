#!/usr/bin/env python3
"""
Generate publication-grade vector PDF figures for the Pilot 1 manuscript:
  - paper/figures/fig1_cross_site_screen.pdf
  - paper/figures/fig2_ladoga_vasterhus_mendelian_ibd.pdf
  - paper/figures/fig3_polish_benchmark_forensics.pdf
Also updates 01_viking_age_pilot/figures/fig1_viking_cross_site_pilot.{pdf,png}.
"""
from __future__ import annotations

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

PAPER_DIR = Path(__file__).resolve().parent
PILOT_DIR = PAPER_DIR.parent
OUT = PILOT_DIR / "outputs"
PFIG = PAPER_DIR / "figures"
RFIG = PILOT_DIR / "figures"
PFIG.mkdir(parents=True, exist_ok=True)
RFIG.mkdir(parents=True, exist_ok=True)

CHR_LEN_CM = {
    "1": 286.3, "2": 268.8, "3": 223.3, "4": 214.5, "5": 204.1, "6": 192.0,
    "7": 187.2, "8": 168.0, "9": 166.3, "10": 180.9, "11": 158.0, "12": 174.7,
    "13": 125.7, "14": 120.2, "15": 141.4, "16": 134.0, "17": 128.5, "18": 117.7,
    "19": 107.7, "20": 108.2, "21": 62.8, "22": 74.1, "X": 180.0,
}


def set_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.8,
        "axes.titlesize": 9.8,
        "axes.labelsize": 8.8,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 7.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def make_fig1() -> None:
    neg = pd.read_csv(OUT / "negative_control_null.tsv", sep="\t")
    cand = pd.read_csv(OUT / "cross_site_candidates.tsv", sep="\t")
    bonf = pd.read_csv(OUT / "bonferroni_cross_site_discoveries.tsv", sep="\t")

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(11.6, 4.7), gridspec_kw={"width_ratios": [1.18, 1.0], "wspace": 0.27})

    known_set = {
        frozenset(("VK144.SG", "VK279.SG")),
        frozenset(("VK183.SG", "VK187.SG")),
        frozenset(("VK342.SG", "VK527.SG")),
        frozenset(("VK342.SG", "VK517.SG")),
    }
    novel_set = {frozenset(("VK20.SG", "wes056.SG"))}

    def cat_row(r):
        k = frozenset((r["id1"], r["id2"]))
        if k in known_set:
            return "known"
        if k in novel_set:
            return "novel"
        return "tier2"

    bonf["cat"] = bonf.apply(cat_row, axis=1)
    bg_c = cand[~cand["pass_discovery"]]

    # --- Panel A: Z_all vs Rdc_all ---
    axA.scatter(neg["Rdc_all"], neg["Z_all"], s=11, c="#cbd5e1", alpha=0.65, edgecolors="none",
                label="Negative controls (n = 600, 0 flagged)", zorder=1)
    axA.scatter(bg_c["Rdc_all"], bg_c["Z_all"], s=12, c="#94a3b8", alpha=0.35, edgecolors="none",
                label="Other scored triggers (Z < 4.43 or symmetry-filtered)", zorder=2)

    b_t2 = bonf[bonf["cat"] == "tier2"]
    b_kn = bonf[bonf["cat"] == "known"]
    b_nv = bonf[bonf["cat"] == "novel"]

    axA.scatter(b_t2["Rdc_all"], b_t2["Z_all"], s=44, marker="s", c="#d97706", edgecolors="white", lw=0.6,
                label="Tier 2: Screening Z, no Tier 1 TV HMM (n = 8)", zorder=4)
    axA.scatter(b_kn["Rdc_all"], b_kn["Z_all"], s=60, marker="D", c="#1d4ed8", edgecolors="white", lw=0.7,
                label="Tier 1: Published cross-site controls (n = 4)", zorder=5)
    axA.scatter(b_nv["Rdc_all"], b_nv["Z_all"], s=115, marker="*", c="#dc2626", edgecolors="white", lw=0.5,
                label="Tier 1: Novel cross-study kin (VK20 × wes056)", zorder=6)

    axA.axhline(4.43, color="#b91c1c", ls="--", lw=1.0, alpha=0.8, zorder=3)
    axA.axhline(5.21, color="#475569", ls=":", lw=0.9, alpha=0.8, zorder=3)
    axA.text(0.778, 4.55, "Screen Z = 4.43", color="#991b1b", fontsize=6.7, fontweight="bold", ha="left", va="bottom")
    axA.text(1.042, 5.38, "Exact Bonf. Z = 5.21", color="#334155", fontsize=6.5, ha="right", va="bottom")
    axA.axvline(1.00, color="#64748b", ls=":", lw=0.8, alpha=0.6)

    ann_A = {
        frozenset(("VK144.SG", "VK279.SG")): ("VK144×VK279\nOxford–Denmark (868 km)", (0.888, 20.5), "#1e3a8a"),
        frozenset(("VK183.SG", "VK187.SG")): ("VK183×VK187\nGreenland (25 km)", (0.835, 16.5), "#1e3a8a"),
        frozenset(("VK342.SG", "VK527.SG")): ("VK342×VK527\nÖland–Skämsta", (0.976, 16.4), "#1e3a8a"),
        frozenset(("VK342.SG", "VK517.SG")): ("VK342×VK517", (0.985, 12.2), "#1e3a8a"),
        frozenset(("VK20.SG", "wes056.SG")): ("VK20×wes056 (1,002 km)\nStaraya Ladoga–Västerhus", (0.858, 9.6), "#991b1b"),
        frozenset(("PCA0333.SG", "PCA0386.SG")): ("PCA0333×PCA0386\n(library mixture)", (0.782, 11.8), "#92400e"),
        frozenset(("PCA0238.SG", "PCA0244.SG")): ("PCA0238×PCA0244/246\n(low overlap, unresolved)", (0.802, 6.4), "#92400e"),
    }
    for _, r in bonf.iterrows():
        k = frozenset((r["id1"], r["id2"]))
        if k in ann_A:
            txt, xy_t, col = ann_A[k]
            axA.annotate(
                txt, xy=(r["Rdc_all"], r["Z_all"]), xytext=xy_t,
                fontsize=7.0, color=col, fontweight="bold" if k in novel_set else "normal",
                arrowprops=dict(arrowstyle="-", color=col, lw=0.7, alpha=0.7),
                bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.80), zorder=7,
            )

    axA.set_xlim(0.775, 1.045)
    axA.set_ylim(-3.2, 24.5)
    axA.set_xlabel("Double-Centered Mismatch Ratio ($R_{\\mathrm{dc,all}}$)")
    axA.set_ylabel("Calibrated Relatedness $Z$-Score ($Z_{\\mathrm{all}}$)")
    axA.set_title("A. Cross-Site Screen (535,547 Pairs, 1,090 Genomes)", loc="left", fontweight="bold", pad=6)
    axA.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#e2e8f0")

    # --- Panel B: Fixed 0.75*e0 Pseudo-Haploid IBD1 HMM Discrimination (LLR_all vs LLR_tv) ---
    axB.scatter(neg["llr_all"], neg["llr_tv"], s=11, c="#cbd5e1", alpha=0.65, edgecolors="none",
                label="Negative controls (n = 600)", zorder=1)
    axB.scatter(b_t2["llr_all"], b_t2["llr_tv"], s=46, marker="s", c="#d97706", edgecolors="white", lw=0.6,
                label="Tier 2: Unresolved / mixture / low overlap (n = 8)", zorder=4)
    axB.scatter(b_kn["llr_all"], b_kn["llr_tv"], s=62, marker="D", c="#1d4ed8", edgecolors="white", lw=0.7,
                label="Tier 1: Published controls (n = 4)", zorder=5)
    axB.scatter(b_nv["llr_all"], b_nv["llr_tv"], s=120, marker="*", c="#dc2626", edgecolors="white", lw=0.5,
                label="Tier 1: VK20 × wes056 (173 cM / 93 cM TV)", zorder=6)

    # Shaded Tier 1 acceptance quadrant
    axB.axvspan(10.0, 68.0, ymin=(3.5 - (-6.0)) / (32.0 - (-6.0)), ymax=1.0, color="#dcfce7", alpha=0.38, zorder=0)
    axB.axvline(10.0, color="#15803d", ls="--", lw=0.9, alpha=0.8)
    axB.axhline(3.5, color="#15803d", ls="--", lw=0.9, alpha=0.8)
    axB.text(66.2, 30.8, "Tier 1 HMM Quadrant\n(In-sample: 5 / 5 Tier 1,\n0 / 600 Controls Flagged)", color="#166534",
             fontsize=6.9, fontweight="bold", ha="right", va="top",
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#86efac", lw=0.6, alpha=0.92))

    ann_B = {
        frozenset(("VK144.SG", "VK279.SG")): ("VK144×VK279\n(614 cM)", (42.5, 5.8), "#1e3a8a"),
        frozenset(("VK342.SG", "VK527.SG")): ("VK342×VK527\n(365 cM)", (37.5, 22.8), "#1e3a8a"),
        frozenset(("VK183.SG", "VK187.SG")): ("VK183×VK187\n(583 cM)", (40.5, 16.5), "#1e3a8a"),
        frozenset(("VK342.SG", "VK517.SG")): ("VK342×VK517\n(238 cM)", (12.0, 27.6), "#1e3a8a"),
        frozenset(("VK20.SG", "wes056.SG")): ("VK20×wes056\n(173 cM, max 62 cM)", (15.5, 14.5), "#991b1b"),
        frozenset(("PCA0333.SG", "PCA0386.SG")): ("PCA0333×PCA0386", (-5.0, 9.8), "#92400e"),
        frozenset(("PCA0238.SG", "PCA0244.SG")): ("PCA0238×PCA0244", (11.5, 5.2), "#92400e"),
    }
    for _, r in bonf.iterrows():
        k = frozenset((r["id1"], r["id2"]))
        if k in ann_B:
            txt, xy_t, col = ann_B[k]
            axB.annotate(
                txt, xy=(r["llr_all"], r["llr_tv"]), xytext=xy_t,
                fontsize=7.0, color=col, fontweight="bold" if k in novel_set else "normal",
                arrowprops=dict(arrowstyle="-", color=col, lw=0.7, alpha=0.7),
                bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.80), zorder=7,
            )

    axB.set_xlim(-6.0, 68.0)
    axB.set_ylim(-6.0, 32.0)
    axB.set_xlabel("Pseudo-Haploid IBD1 HMM Log-Likelihood Ratio ($\\mathrm{LLR}_{\\mathrm{all}}$)")
    axB.set_ylabel("Transversion-Only HMM $\\mathrm{LLR}_{\\mathrm{tv}}$")
    axB.set_title("B. $0.75\\,e_0$ IBD1 HMM Separation (All SNPs vs. Transversions)", loc="left", fontweight="bold", pad=6)
    axB.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#e2e8f0")

    fig.subplots_adjust(left=0.06, right=0.98, top=0.90, bottom=0.12, wspace=0.26)
    fig.savefig(PFIG / "fig1_cross_site_screen.pdf", bbox_inches="tight")
    fig.savefig(RFIG / "fig1_viking_cross_site_pilot.pdf", bbox_inches="tight")
    fig.savefig(RFIG / "fig1_viking_cross_site_pilot.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Wrote fig1_cross_site_screen.pdf & updated fig1_viking_cross_site_pilot.{pdf,png}")


def make_fig2() -> None:
    c1_tr = pd.read_csv(OUT / "c1_ibd_tracts.tsv", sep="\t")
    k1_tr = pd.read_csv(OUT / "k1_ancibd_tracts.tsv", sep="\t")
    c1_raw = pd.read_csv(OUT / "c1_raw_bam_tract_verification.tsv", sep="\t").set_index("region")
    k1_raw = pd.read_csv(OUT / "k1_raw_bam_anchor_verification.tsv", sep="\t")
    ped = pd.read_csv(OUT / "c1_upgraded_pedigree_posterior.tsv", sep="\t")

    fig = plt.figure(figsize=(11.8, 6.8))
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.25, 1.0], width_ratios=[1.15, 1.0], hspace=0.40, wspace=0.28)

    # --- Panel A (Top full width): Mendelian IBD Tract Nesting Ideogram across chromosomes ---
    axA = fig.add_subplot(gs[0, :])
    show_chrs = ["1", "2", "3", "4", "5", "6", "7", "9", "10", "11", "12", "14", "15", "16", "19", "22", "X"]
    y_pos = np.arange(len(show_chrs))

    # Extract ancIBD >=8 cM tracts for mother mbv111, daughter wes056, brother mbv250 (anchors)
    m111_aut = k1_tr[(k1_tr["dataset"] == "full_23chr_mbv111") & (k1_tr["iid1"] == "VK20") & (k1_tr["iid2"] == "mbv111") & (k1_tr["len_cm"] >= 8.0)].copy()
    m111_x = k1_tr[(k1_tr["dataset"] == "anc5_chrX") & (k1_tr["iid1"] == "VK20") & (k1_tr["iid2"] == "mbv111")].copy()
    m111_all = pd.concat([m111_aut, m111_x], ignore_index=True)
    m111_all["chrom"] = m111_all["chrom"].astype(str)

    w56_all = c1_tr[(c1_tr["engine"].isin(["ancIBD_v0.8", "ancIBD_chrX"])) & (c1_tr["len_cm"] >= 8.0)].copy()
    w56_all["chrom"] = w56_all["chrom"].astype(str)

    b250_all = k1_tr[(k1_tr["dataset"].isin(["anc5_chr14_22", "anc5_chrX"])) & (k1_tr["iid1"] == "VK20") & (k1_tr["iid2"] == "mbv250") & (k1_tr["len_cm"] >= 8.0)].copy()
    b250_all["chrom"] = b250_all["chrom"].astype(str)

    for idx, ch in enumerate(show_chrs):
        L = CHR_LEN_CM[ch]
        # Chromosome backbone
        axA.barh(idx, L, height=0.66, color="#f1f5f9", edgecolor="#cbd5e1", lw=0.6, zorder=1)
        # Mother mbv111 (top sub-bar)
        sub_m = m111_all[m111_all["chrom"] == ch]
        for _, r in sub_m.iterrows():
            col = "#94a3b8" if (ch == "6" and r["start_bp"] >= 24e6 and r["end_bp"] <= 42e6) or (ch == "1" and r["start_bp"] >= 118e6 and r["end_bp"] <= 152e6) else "#1d4ed8"
            axA.barh(idx + 0.19, r["len_cm"], left=r["start_cm"], height=0.20, color=col, edgecolor="none", zorder=3)
        # Daughter wes056 (middle sub-bar)
        sub_w = w56_all[w56_all["chrom"] == ch]
        for _, r in sub_w.iterrows():
            if ch == "1" and r["start_bp"] >= 170e6:
                col = "#d97706"  # Paternal mbv190 segment!
            elif ch == "6" and r["start_bp"] >= 24e6 and r["end_bp"] <= 42e6:
                col = "#94a3b8"  # MHC
            else:
                col = "#dc2626"
            axA.barh(idx - 0.02, r["len_cm"], left=r["start_cm"], height=0.20, color=col, edgecolor="none", zorder=4)
        # Brother mbv250 (bottom sub-bar on tested anchor chromosomes chr14, chr22, chrX)
        sub_b = b250_all[b250_all["chrom"] == ch]
        for _, r in sub_b.iterrows():
            axA.barh(idx - 0.23, r["len_cm"], left=r["start_cm"], height=0.20, color="#059669", edgecolor="none", zorder=5)

    # Annotate key Mendelian anchor lengths on right side
    anchor_notes = {
        "1": "chr1q: 15.1 cM paternal (mbv190)",
        "3": "52.4 cM (mbv111) → 42.9 cM (wes056)",
        "9": "27.7 → 17.8 cM (+17.2 cM)",
        "14": "64.3 cM (mbv111 & wes056) / 33.3 cM (mbv250)",
        "22": "25.3 cM (mbv111) → 19.8 cM (wes056) / 0 cM (mbv250)",
        "X": "53.7 cM (mbv111) → 51.7 cM (mbv250) / 45.5 cM (wes056)",
    }
    for ch, note in anchor_notes.items():
        idx = show_chrs.index(ch)
        axA.text(CHR_LEN_CM[ch] + 3.5, idx, note, va="center", ha="left", fontsize=7.0,
                 color="#92400e" if ch == "1" else "#1e293b", fontweight="bold" if ch in ("14", "X", "3") else "normal")

    axA.set_yticks(y_pos)
    axA.set_yticklabels([f"chr{c}" for c in show_chrs], fontsize=7.6)
    axA.invert_yaxis()
    axA.set_xlim(0, 420)
    axA.set_xlabel("Genetic Position (cM, GRCh37)")
    axA.set_title("A. Mendelian IBD1 Nesting: Staraya Ladoga VK20 vs. Västerhus kindred-1 (ancIBD v0.8, ≥ 8 cM)", loc="left", fontweight="bold", pad=6)
    handles = [
        mpatches.Patch(color="#1d4ed8", label="Mother mbv111 (316.5 cM clean autosomal + 53.7 cM chrX)"),
        mpatches.Patch(color="#dc2626", label="Daughter wes056 / Lady 56 (225.2 cM maternal autosomal + 45.5 cM chrX)"),
        mpatches.Patch(color="#059669", label="Full brother mbv250 (anchor chr14 33.3 cM, chrX 51.7 cM)"),
        mpatches.Patch(color="#d97706", label="Paternal chr1q segment via mbv190 (15.1 cM)"),
        mpatches.Patch(color="#94a3b8", label="Masked / excluded MHC or chr1 pericentromere"),
    ]
    axA.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.998, 0.77), frameon=True,
               facecolor="white", framealpha=0.96, edgecolor="#e2e8f0", fontsize=6.6)

    # --- Panel B: Imputation-Free Raw-BAM Validation & Brother Haploid chrX Collapse ---
    axB = fig.add_subplot(gs[1, 0])
    b250_xin = float(k1_raw[(k1_raw["sample_id"] == "mbv250") & (k1_raw["region"] == "chrX_46cM_INSIDE")]["raw_ibs0_vs_VK20"].iloc[0])
    b250_xout = float(k1_raw[(k1_raw["sample_id"] == "mbv250") & (k1_raw["region"] == "chrX_46cM_OUTSIDE")]["raw_ibs0_vs_VK20"].iloc[0])
    b190_xin = float(k1_raw[(k1_raw["sample_id"] == "mbv190") & (k1_raw["region"] == "chrX_46cM_INSIDE")]["raw_ibs0_vs_VK20"].iloc[0])
    b190_xout = float(k1_raw[(k1_raw["sample_id"] == "mbv190") & (k1_raw["region"] == "chrX_46cM_OUTSIDE")]["raw_ibs0_vs_VK20"].iloc[0])
    m190_c1 = pd.read_csv(OUT / "k1_mbv190_chr1_and_clean_qc.tsv", sep="\t").set_index("check")
    b190_c1in = float(m190_c1.loc["mbv190_chr1_175.4-193.4Mb_INSIDE", "raw_ibs0_vs_VK20"])
    b190_c1out = float(m190_c1.loc["mbv190_chr1_flank_OUTSIDE", "raw_ibs0_vs_VK20"])
    ibs_in = float(c1_raw.loc["POOLED_INSIDE_CALLED_TRACTS", "raw_ibs0_2x"])
    ibs_out = float(c1_raw.loc["POOLED_OUTSIDE_CALLED_TRACTS", "raw_ibs0_2x"])
    r_in_tv = float(c1_raw.loc["POOLED_INSIDE_CALLED_TRACTS", "raw_R_tv"])
    r_out_tv = float(c1_raw.loc["POOLED_OUTSIDE_CALLED_TRACTS", "raw_R_tv"])

    cats = [
        "VK20×wes056\nAutosomal\n(≥2×)",
        "VK20×wes056\nchrX PL\nMismatch",
        "VK20×mbv250\nBrother chrX\n(11×)",
        "VK20×mbv190\nFather chr1q\n(16×)",
        "VK20×mbv190\nFather chrX\nControl",
    ]
    c1_xpl = pd.read_csv(OUT / "c1_chrx_pl_verification.tsv", sep="\t").set_index("region")
    w_xin = float(c1_xpl.loc["chrX_INSIDE_71.5-123.5Mb", "unimputed_wes_hom_mism_rate"])
    w_xout = float(c1_xpl.loc["chrX_OUTSIDE_tract", "unimputed_wes_hom_mism_rate"])

    vals_in = [ibs_in * 100, w_xin * 100, b250_xin * 100, b190_c1in * 100, b190_xin * 100]
    vals_out = [ibs_out * 100, w_xout * 100, b250_xout * 100, b190_c1out * 100, b190_xout * 100]
    x = np.arange(len(cats))
    w = 0.37
    b1 = axB.bar(x - w / 2, vals_in, width=w, color="#dc2626", label="Inside called IBD tract(s)", zorder=3)
    b2 = axB.bar(x + w / 2, vals_out, width=w, color="#94a3b8", label="Outside called IBD tract(s)", zorder=3)
    for i, (bar, v) in enumerate(zip(b1, vals_in)):
        dx = -0.05 if i == 4 else 0.0
        axB.text(bar.get_x() + bar.get_width() / 2 + dx, v + 0.5, f"{v:.2f}%", ha="center", va="bottom", fontsize=6.2, color="#991b1b", fontweight="bold")
    for i, (bar, v) in enumerate(zip(b2, vals_out)):
        dx = 0.05 if i == 4 else 0.0
        axB.text(bar.get_x() + bar.get_width() / 2 + dx, v + 0.5, f"{v:.1f}%", ha="center", va="bottom", fontsize=6.2, color="#475569")

    axB.set_xticks(x)
    axB.set_xticklabels(cats, fontsize=6.8)
    axB.set_ylim(0, 27.5)
    axB.set_ylabel("Raw Opposite-Allele Mismatch / IBS0 (%)")
    axB.set_title(f"B. Raw-Read Validation (Autosomal TV Ratio = {r_in_tv / r_out_tv:.3f})", loc="left", fontweight="bold", pad=6)
    axB.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#e2e8f0", fontsize=7.0)

    # --- Panel C: Upgraded Full + Half Pedigree Degree Posterior ---
    axC = fig.add_subplot(gs[1, 1])
    p_m111 = ped[ped["target"].str.contains("mbv111")].copy()
    p_w56 = ped[ped["target"].str.contains("wes056")].copy()
    # Aggregate by degree (Full + Half stacked) for clean visual readability
    deg_labels = ["Deg 3", "Deg 4", "Deg 5", "Deg 6", "Deg 7", "Unrelated"]
    def agg_deg(df):
        full_v, half_v = [], []
        for d in [3, 4, 5, 6, 7]:
            rf = df[df["model"] == f"Degree_{d}_Full"]["posterior_prob"].sum()
            rh = df[df["model"] == f"Degree_{d}_Half"]["posterior_prob"].sum()
            full_v.append(rf * 100.0)
            half_v.append(rh * 100.0)
        ru = df[df["model"].str.contains("Unrel")]["posterior_prob"].sum() * 100.0
        full_v.append(ru)
        half_v.append(0.0)
        return np.array(full_v), np.array(half_v)

    mf, mh = agg_deg(p_m111)
    wf, wh = agg_deg(p_w56)
    xd = np.arange(len(deg_labels))
    w = 0.36
    axC.bar(xd - w / 2, mf, width=w, color="#1d4ed8", label="VK20 × mbv111 (Full)")
    axC.bar(xd - w / 2, mh, bottom=mf, width=w, color="#60a5fa", label="VK20 × mbv111 (Half)")
    axC.bar(xd + w / 2, wf, width=w, color="#dc2626", label="VK20 × wes056 maternal (Full)")
    axC.bar(xd + w / 2, wh, bottom=wf, width=w, color="#fca5a5", label="VK20 × wes056 maternal (Half)")
    for i in range(len(deg_labels)):
        mt, wt = mf[i] + mh[i], wf[i] + wh[i]
        if mt >= 3.0:
            axC.text(xd[i] - w / 2, mt + 1.5, f"{mt:.0f}%", ha="center", va="bottom", fontsize=6.9, color="#1e3a8a", fontweight="bold")
        if wt >= 3.0:
            axC.text(xd[i] + w / 2, wt + 1.5, f"{wt:.0f}%", ha="center", va="bottom", fontsize=6.9, color="#991b1b", fontweight="bold")

    axC.set_xticks(xd)
    axC.set_xticklabels(deg_labels, fontsize=7.8)
    axC.set_ylim(0, 96)
    axC.set_ylabel("Posterior Probability (%)")
    axC.set_title("C. Clean Autosomal Pedigree Posterior (Gene-Dropping)", loc="left", fontweight="bold", pad=6)
    axC.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#e2e8f0", fontsize=6.2)

    fig.savefig(PFIG / "fig2_ladoga_vasterhus_mendelian_ibd.pdf", bbox_inches="tight")
    plt.close(fig)
    print("Wrote fig2_ladoga_vasterhus_mendelian_ibd.pdf")


def make_fig3() -> None:
    dos = pd.read_csv(OUT / "c23_chr_dosage_profiles.tsv", sep="\t")
    eur = pd.read_csv(OUT / "c23_eur_calibrated_gp_summary.tsv", sep="\t").set_index("pair")

    fig = plt.figure(figsize=(12.0, 5.7))
    gs = gridspec.GridSpec(4, 2, width_ratios=[1.30, 1.0], hspace=0.58, wspace=0.42, top=0.89, bottom=0.10, left=0.06, right=0.98)
    fig.text(0.06, 0.945, "A. 22-Chromosome EUR-Calibrated Dosage Profiles (GP ≥ 0.80)", fontsize=9.8, fontweight="bold")

    prof_specs = [
        ("PCA0244_PCA0246", "Rumin full brothers: PCA0244 × PCA0246 (0.21× / 0.18×; sd = 0.070)", "#1d4ed8", "IBD0 (chr15/22) + IBD2 (chr13/14)"),
        ("PCA0333_PCA0386", "Cluster 3 audit: PCA0333 × PCA0386 (135 km; sd = 0.024)", "#d97706", "Uniform depression (library mixture)"),
        ("PCA0238_PCA0244", "Cluster 2 cross-site: PCA0238 × PCA0244 (87 km; sd = 0.025)", "#64748b", "Flat baseline (unresolved)"),
        ("PCA0244_PCA0333", "Unrelated Polish negative control: PCA0244 × PCA0333 (sd = 0.019)", "#475569", "Negative control (0.0 cM)"),
    ]
    chrs = dos["chr"].values
    for r_idx, (col_k, title, col, badge) in enumerate(prof_specs):
        ax = fig.add_subplot(gs[r_idx, 0])
        vals = dos[col_k].values
        ax.axhline(0.96, color="#94a3b8", ls="--", lw=0.8, alpha=0.7)
        ax.axhline(0.75, color="#cbd5e1", ls=":", lw=0.8, alpha=0.7)
        ax.plot(chrs, vals, color=col, lw=1.15, marker="o", markersize=3.6, markerfacecolor=col, markeredgecolor="white", markeredgewidth=0.4)
        ax.fill_between(chrs, vals, 0.96, where=(vals < 0.96), color=col, alpha=0.16)
        ax.set_ylim(0.58, 1.15)
        ax.set_xlim(0.3, 22.7)
        ax.set_xticks(range(1, 23))
        if r_idx < 3:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel("Autosome")
        ax.set_yticks([0.65, 0.80, 0.95])
        ax.set_ylabel("Dosage $R$", fontsize=7.8)
        ax.set_title(title, loc="left", fontsize=8.1, fontweight="bold", color="#1e293b", pad=2)
        ax.text(22.4, 1.12, badge, ha="right", va="top", fontsize=6.8, color=col, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.16", fc="white", ec=col, lw=0.5, alpha=0.92))

    # --- Panel B (Right): 1000G EUR-AF GP-Cotterman IBD1 vs IBD2 comparison across all 7 Polish pairs ---
    axB = fig.add_subplot(gs[:, 1])
    order = [
        ("PCA0244 x PCA0246", "PCA0244×PCA0246\n(Rumin full brothers)"),
        ("PCA0333 x PCA0386", "PCA0333×PCA0386\n(Library mixture)"),
        ("PCA0238 x PCA0246", "PCA0238×PCA0246\n(Cluster 2, 0.09×)"),
        ("PCA0238 x PCA0244", "PCA0238×PCA0244\n(Cluster 2, 0.09×)"),
        ("PCA0238 x PCA0333", "PCA0238×PCA0333\n(Negative control, 0.09×)"),
        ("PCA0244 x PCA0333", "PCA0244×PCA0333\n(Negative control)"),
        ("PCA0246 x PCA0333", "PCA0246×PCA0333\n(Negative control)"),
    ]
    yb = np.arange(len(order))
    ibd1_v = [float(eur.loc[p, "eur_uhmm_ibd1_ge8"]) for p, _ in order]
    ibd2_v = [float(eur.loc[p, "eur_uhmm_ibd2_ge8"]) for p, _ in order]
    cols1 = ["#2563eb", "#d97706", "#94a3b8", "#94a3b8", "#cbd5e1", "#cbd5e1", "#cbd5e1"]

    axB.barh(yb, ibd1_v, height=0.58, color=cols1, label="EUR-GP IBD1 (≥ 8 cM)")
    axB.barh(yb, ibd2_v, left=ibd1_v, height=0.58, color="#dc2626", label="EUR-GP IBD2 (≥ 8 cM)")
    for i, (v1, v2) in enumerate(zip(ibd1_v, ibd2_v)):
        tot = v1 + v2
        lbl = f"{tot:,.0f} cM ({v2:.0f} IBD2)" if v2 > 0 else f"{tot:,.1f} cM"
        axB.text(tot + 45, i, lbl, va="center", ha="left", fontsize=7.3,
                 color="#1e3a8a" if i == 0 else ("#92400e" if i == 1 else "#475569"),
                 fontweight="bold" if i in (0, 1) else "normal")

    axB.set_yticks(yb)
    axB.set_yticklabels([lbl for _, lbl in order], fontsize=7.6)
    axB.invert_yaxis()
    axB.set_xlim(0, 3650)
    axB.set_xlabel("Total Unphased EUR-AF GP-Cotterman IBD (cM)")
    axB.set_title("B. Polish Benchmark: EUR-AF GP-Cotterman IBD1 & IBD2", loc="left", fontweight="bold", pad=6)
    handles_b = [
        mpatches.Patch(color="#2563eb", label="Autosomal IBD1 (≥ 8 cM)"),
        mpatches.Patch(color="#dc2626", label="Autosomal IBD2 (full siblings)"),
        mpatches.Patch(color="#d97706", label="Library mixture artifact"),
        mpatches.Patch(color="#94a3b8", label="Unresolved / negative control"),
    ]
    axB.legend(handles=handles_b, loc="lower right", frameon=True, facecolor="white", edgecolor="#e2e8f0", fontsize=7.0)

    fig.savefig(PFIG / "fig3_polish_benchmark_forensics.pdf", bbox_inches="tight")
    plt.close(fig)
    print("Wrote fig3_polish_benchmark_forensics.pdf")


def main() -> None:
    set_style()
    make_fig1()
    make_fig2()
    make_fig3()


if __name__ == "__main__":
    main()
