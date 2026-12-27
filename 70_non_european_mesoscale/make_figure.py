#!/usr/bin/env python3
"""Build 4-panel summary figure for Study 70 (70_non_european_mesoscale).

Reads exclusively from tracked TSV outputs in 70_non_european_mesoscale/outputs/
and writes figures/study70_non_european_mesoscale.{png,pdf}.
"""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import numpy as np

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

CORR_COLORS = {
    "A_Africa_IndianOcean": "#D95F02",
    "B_South_Central_Asia": "#7570B3",
    "C_East_SE_Asia": "#1B9E77",
    "D_Americas_Oceania": "#1F78B4",
    "Ref_Calib": "#5C646D",
}
CORR_SHORT = {
    "A_Africa_IndianOcean": "A: Africa & Indian Ocean",
    "B_South_Central_Asia": "B: South/Central Asia",
    "C_East_SE_Asia": "C: East & SE Asia",
    "D_Americas_Oceania": "D: Americas & Oceania",
    "Ref_Calib": "Study 52 Calibration",
}


def load_tsv(name: str) -> list[dict[str, str]]:
    with (OUT / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def parse_nnls_weights(wstr: str) -> dict[str, float]:
    out = {}
    for part in wstr.split(";"):
        part = part.strip()
        if not part or "=" not in part:
            continue
        k, v = part.split("=", 1)
        val = float(v.split("±")[0])
        out[k.strip()] = val
    return out


def main() -> int:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.8,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    fig = plt.figure(figsize=(18.5, 13.8), dpi=300, facecolor="white")
    outer = gridspec.GridSpec(
        2, 2, figure=fig,
        left=0.118, right=0.978, top=0.918, bottom=0.055,
        wspace=0.34, hspace=0.28,
        height_ratios=[1.05, 1.05],
        width_ratios=[1.00, 1.06],
    )

    fig.suptitle(
        "Study 70: Non-European Ancient-to-Modern Mesoscale Continuity, Diploid ROH Calibration & ROH-Anchored Haplotype Probing",
        fontsize=13.2, fontweight="bold", y=0.972, color="#1A1F24",
    )
    fig.text(
        0.5, 0.947,
        "Zero-download Phase 1 across 4 corridors (3,121 unrelated modern .DG genomes; 2,413 ancient genomes; 600,897 AK pairs; 200,074 exhaustive 1400–1900 CE pairs; 136 hapROH blocks)",
        ha="center", va="center", fontsize=8.8, color="#4A5568",
    )

    # =========================================================================
    # PANEL A: Global Non-European Diploid ROH / Endogamy Benchmark
    # =========================================================================
    axA = fig.add_subplot(outer[0, 0])
    roh_rows = {r["stratum"]: r for r in load_tsv("module2_modern_roh_summary.tsv")}
    pick_roh = [
        ("Mod_Brazil_Surui", "Surui (BR)"),
        ("Mod_Brazil_Karitiana", "Karitiana (BR)"),
        ("Mod_Nepal_Kusunda", "Kusunda (NP)"),
        ("Mod_Tajikistan_Pamiri", "Pamiri (TJ)"),
        ("Mod_Mexico_Pima", "Pima (MX)"),
        ("Mod_SouthAfrica_KhomaniSan", "Khomani San (ZA)"),
        ("Mod_Calib_BedouinB", "BedouinB [S52]"),
        ("Mod_Brunei_Dusun", "Dusun (BN)"),
        ("Mod_Pakistan_Balochi", "Balochi (PK)"),
        ("Mod_Taiwan_Atayal", "Atayal (TW)"),
        ("Mod_Pakistan_Kalash", "Kalash (PK)"),
        ("Mod_Pakistan_Makrani", "Makrani (PK)"),
        ("Mod_Calib_BedouinA", "BedouinA [S52]"),
        ("Mod_Mexico_Mixe", "Mixe (MX)"),
        ("Mod_Colombia_Piapoco", "Piapoco (CO)"),
        ("Mod_Philippines_Igorot", "Igorot (PH)"),
        ("Mod_Calib_Druze", "Druze [S52]"),
        ("Mod_PNG_Papuan", "Papuan (PG)"),
        ("Mod_China_Lahu", "Lahu (CN)"),
        ("Mod_Algeria_Mozabite", "Mozabite (DZ)"),
        ("Mod_SriLanka_STU", "STU (LK)"),
        ("Mod_Calib_Palestinian", "Palestinian [S52]"),
        ("Mod_China_Miao", "Miao (CN)"),
        ("Mod_Colombia_CLM", "CLM (CO)"),
        ("Mod_India_GIH", "GIH (IN)"),
        ("Mod_Peru_PEL", "PEL (PE)"),
        ("Mod_Mexico_Mayan", "Mayan (MX)"),
        ("Mod_Kenya_LWK", "LWK (KE; YRI/CHB/JPT=0)"),
        ("Mod_Ref_CEU", "CEU [S52]"),
    ]
    labels_a, vals_a, p90_a, cols_a, ns_a = [], [], [], [], []
    for st, disp in pick_roh:
        r = roh_rows[st]
        labels_a.append(f"{disp} (n={r['n_unrel']})")
        vals_a.append(float(r["median_roh_ge4_cm"]))
        p90_a.append(float(r["p90_roh_ge4_cm"]))
        cols_a.append(CORR_COLORS[r["corridor"]])
        ns_a.append(int(r["n_unrel"]))

    y_a = np.arange(len(labels_a))[::-1]
    axA.axvspan(0, 30, color="#F4FBF7", zorder=0)
    axA.axvspan(30, 100, color="#FFFDF2", zorder=0)
    axA.axvspan(100, 560, color="#FFF5F3", zorder=0)
    axA.axvline(30, color="#8A99A8", linestyle="--", lw=0.85, zorder=1)
    axA.axvline(100, color="#B85D5D", linestyle="--", lw=0.85, zorder=1)

    bars = axA.barh(y_a, vals_a, height=0.72, color=cols_a, alpha=0.88, edgecolor="none", zorder=3)
    for yi, v, p90, n in zip(y_a, vals_a, p90_a, ns_a):
        if n >= 5 and p90 > v + 3:
            p90_cap = min(p90, 535.0)
            axA.plot([v, p90_cap], [yi, yi], color="#2D3748", lw=0.9, alpha=0.65, zorder=4)
            axA.scatter([p90_cap], [yi], s=10, color="#2D3748", alpha=0.75, zorder=5, marker="|" if p90 > 535 else "o")
        txt_x = max(v, min(p90, 535.0) if (n >= 5 and p90 > v + 3) else v) + 6
        if txt_x > 495:
            axA.text(v - 6, yi, f"{v:.0f}", va="center", ha="right", fontsize=7.0, color="white", fontweight="bold", zorder=6)
        else:
            axA.text(txt_x, yi, f"{v:.1f}" if v < 100 else f"{v:.0f}", va="center", ha="left", fontsize=6.9, color="#2D3748", zorder=6)

    axA.set_yticks(y_a)
    axA.set_yticklabels(labels_a, fontsize=7.3)
    axA.set_xlim(0, 550)
    axA.set_ylim(-0.7, len(labels_a) + 1.55)
    axA.set_xlabel("Median Diploid ROH ≥ 4 cM (cM; dot = P90 where n ≥ 5)")
    axA.set_title("A. Global Non-European Diploid ROH Benchmark (Module 2)", loc="left", pad=8)
    axA.text(15, len(labels_a) + 1.25, "LOW\n<30", ha="center", va="top", fontsize=6.7, color="#2F6F4E", fontweight="bold")
    axA.text(65, len(labels_a) + 1.25, "MOD\n30–100", ha="center", va="top", fontsize=6.7, color="#8C6D1F", fontweight="bold")
    axA.text(320, len(labels_a) + 1.15, "HIGH FOUNDER / ENDOGAMY (≥100 cM)", ha="center", va="top", fontsize=7.0, color="#9B2C2C", fontweight="bold")

    handles_a = [mpatches.Patch(color=CORR_COLORS[k], label=CORR_SHORT[k]) for k in CORR_SHORT]
    axA.legend(handles=handles_a, loc="lower right", frameon=True, framealpha=0.92, edgecolor="#CBD5E0", fontsize=7.1)

    # =========================================================================
    # PANEL B: Pre-Registered Transversion f4 Symmetry Contrasts
    # =========================================================================
    axB = fig.add_subplot(outer[0, 1])
    f4_rows = {r["contrast"]: r for r in load_tsv("module1_f4_contrasts.tsv")}
    # (contrast_key, display_label, sign_flip_so_label_is_pos)
    pick_f4 = [
        ("Kulubnarti_Somali_vs_LWK", "A: Kulubnarti 830 CE: Somali > LWK", +1),
        ("Swahili_Mtwapa_vs_Tanzania_GIH", "A: Swahili Mtwapa > Tanzania (GIH)", +1),
        ("Makrani_African_polarity_LWK_vs_YRI", "A: Makrani African: LWK > YRI", +1),
        ("Makwasinyi_1800CE_BantuKenya_vs_PastoralN", "A: Makwasinyi 1800 CE: PastoralN > BantuKE", -1),
        ("Swahili_Mtwapa_BantuKenya_vs_YRI", "A: Swahili Mtwapa: BantuKE > YRI", +1),
        ("KazakhKhanate_1750CE_Kyrgyz_vs_Hazara", "B: Kazakh Khanate 1750 CE: Kyrgyz > Hazara", +1),
        ("RoopkundA_GIH_vs_PJL", "B: Roopkund-A 850 CE: GIH > PJL", +1),
        ("RoopkundB_Crete_vs_Iranian", "B: Roopkund-B 1810 CE: Crete > Iranian", +1),
        ("Pathan_SwatHist_vs_SwatIA", "B: Pathan symmetry: Swat Med vs IA", +1),
        ("Nagabaka_Okinawa_Jomon_vs_Kofun", "C: Nagabaka 1808 CE: Jomon > Kofun", +1),
        ("Taiwan_Hanben_Ami_vs_CHS", "C: Taiwan Hanben: Ami > CHS", +1),
        ("Thailand_LogCoffin_Cambodian_vs_CDX", "C: Log Coffin Thai: CDX > Cambodian", -1),
        ("Huatuyan_1550CE_CDX_vs_KHV", "C: Huatuyan 1550 CE (GX): CDX > KHV", +1),
        ("Vietnam_DongSon_KHV_vs_CHS", "C: Vietnam Dong Son: KHV > CHS", +1),
        ("Dasongshan_1500CE_Miao_vs_CDX", "C: Dasongshan 1500 CE (GZ): Miao > CDX", +1),
        ("PNG_Nebira_1580CE_Ami_vs_Papuan_vs_Nasioi", "D: PNG Nebira 1580 CE: Papuan > Nasioi", -1),
        ("Mayan_ChichenItza_vs_MexicoOther", "D: Mod Mayan: Chichén Itzá > Mex-Other", +1),
        ("PEL_LocalSpec_PeruAndes_vs_ColombiaMuisca", "D: Mod PEL: Peru Andes > Muisca", +1),
        ("CLM_LocalSpec_ColombiaMuisca_vs_Taino", "D: Mod CLM: Muisca > Taíno", +1),
        ("Catoctin_1820CE_Kongo_vs_YRI", "D: Catoctin 1820 CE: YRI > Kongo", -1),
        ("PUR_Taino_vs_CubaPreCeramic", "D: Mod PUR: Taíno > Cuba Pre-Ceramic", +1),
        ("Calib_BedouinB_vs_Palestinian_TellElHesi", "Calib [S52]: Tell el-Hesi BedouinB > Pal", +1),
    ]
    y_b = np.arange(len(pick_f4))[::-1]
    z_tv_b, z_all_b, col_b, lbl_b = [], [], [], []
    for k, disp, sgn in pick_f4:
        r = f4_rows[k]
        z_tv_b.append(sgn * float(r["z_tv"]))
        z_all_b.append(sgn * float(r["z_all"]))
        col_b.append(CORR_COLORS[r["corridor"]])
        lbl_b.append(disp)

    axB.axvspan(-3, 3, color="#EDF2F7", zorder=0)
    axB.axvline(0, color="#4A5568", lw=0.8, zorder=1)
    axB.axvline(3, color="#A0AEC0", linestyle=":", lw=0.8, zorder=1)
    axB.axvline(-3, color="#A0AEC0", linestyle=":", lw=0.8, zorder=1)

    for yi, zt, za, c in zip(y_b, z_tv_b, z_all_b, col_b):
        axB.plot([0, zt], [yi, yi], color=c, lw=2.3, alpha=0.85, zorder=3)
        axB.scatter([zt], [yi], s=36, color=c, edgecolor="white", linewidth=0.5, zorder=5)
        axB.scatter([za], [yi], s=22, facecolors="none", edgecolors=c, linewidth=0.9, zorder=4, alpha=0.8)
        x_txt = max(zt, za) + 0.8 if zt >= 0 else min(zt, za) - 0.8
        ha = "left" if zt >= 0 else "right"
        axB.text(x_txt, yi, f"{zt:+.1f}", va="center", ha=ha, fontsize=7.2, color="#1A202C", fontweight="bold")

    axB.set_yticks(y_b)
    axB.set_yticklabels(lbl_b, fontsize=7.5)
    axB.set_xlim(-5.5, 44.5)
    axB.set_ylim(-0.7, len(pick_f4) + 0.65)
    axB.set_xlabel("5 cM Block-Jackknife f4 Z-score (filled = TV-only primary; open = all-SNP)")
    axB.set_title("B. Transversion-Replicated f4 Continuity & Specificity (Module 1)", loc="left", pad=8)
    axB.text(0, len(pick_f4) + 0.35, "|Z| < 3", ha="center", va="top", fontsize=6.7, color="#718096", fontweight="bold")

    # =========================================================================
    # PANEL C: Ancient-Anchored TV-Only NNLS Continuity Profiles (4 nested strips)
    # =========================================================================
    nnls_rows = {(r["model"], r["target"]): parse_nnls_weights(r["weights_tv"]) for r in load_tsv("module1_nnls_models.tsv")}
    c_grid = gridspec.GridSpecFromSubplotSpec(4, 1, subplot_spec=outer[1, 0], hspace=0.98, height_ratios=[3.2, 5.4, 5.4, 5.6])

    c_specs = [
        (
            "A_Africa_IndianOcean_5src",
            "C1. Corridor A: Swahili Coast & Makrani",
            [
                ("Anc_Swahili_Mtwapa_1250_1740CE", "Swahili Mtwapa (KE)"),
                ("Anc_Swahili_Tanzania_1400_1650CE", "Swahili Tanzania"),
                ("Mod_Pakistan_Makrani", "Makrani (PK)"),
            ],
            [
                ("Anc_Kenya_Makwasinyi_1800CE", "Makwasinyi", "#E67E22"),
                ("Mod_Nigeria_YRI", "YRI", "#A04000"),
                ("Anc_EastAfrica_PastoralN", "PastoralN", "#F4D03F"),
                ("Mod_Iran_Iranian", "Iranian", "#5DADE2"),
                ("Mod_India_GIH", "GIH", "#7D3C98"),
            ],
        ),
        (
            "B_SouthCentralAsia_5src",
            "C2. Corridor B: South/Central Asia & Himalayas",
            [
                ("Anc_Swat_IA", "Swat IA (-905 CE)"),
                ("Anc_Swat_Historic_Med", "Swat Med (102 CE)"),
                ("Anc_India_Roopkund_A_800CE", "Roopkund-A (850 CE)"),
                ("Mod_India_GIH", "Mod GIH (IN)"),
                ("Mod_Bangladesh_BEB", "Mod BEB (BD)"),
                ("Anc_Kazakhstan_EarlyMod_1750CE", "KazakhKhanate 1750"),
            ],
            [
                ("Anc_CentralAsia_BMAC", "BMAC", "#8E44AD"),
                ("Anc_Steppe_Kazakhstan_MLBA", "Steppe MLBA", "#3498DB"),
                ("Mod_India_Irula", "Irula/AASI", "#E67E22"),
                ("Anc_Tibet_Hist_1000_1325CE", "Tibet/EA", "#1ABC9C"),
                ("Mod_Kenya_LWK", "LWK", "#95A5A6"),
            ],
        ),
        (
            "C_EastSEAsia_6src",
            "C3. Corridor C: SW China, Okinawa & Japan",
            [
                ("Anc_Guangxi_Hist_Huatuyan_1550CE", "Huatuyan 1550 (GX)"),
                ("Anc_Guizhou_Hist_Dasongshan_1500CE", "Dasongshan 1500 (GZ)"),
                ("Mod_China_Miao", "Mod Miao (CN)"),
                ("Mod_China_Yi", "Mod Yi (CN)"),
                ("Anc_Okinawa_Nagabaka_to1808CE", "Nagabaka 1808 (OKN)"),
                ("Mod_Japan_JPT", "Mod JPT (JP)"),
            ],
            [
                ("Anc_YellowRiver_Neol_BA", "YellowRiver", "#2E86C1"),
                ("Anc_Guangxi_Pre500CE", "GuangxiPre500", "#16A085"),
                ("Anc_Tibet_Pre1000CE", "Tibet", "#AF7AC5"),
                ("Anc_NEChina_Amur", "Amur", "#5D6D7E"),
                ("Anc_Japan_Jomon", "Jomon", "#E74C3C"),
                ("Anc_Steppe_Kazakhstan_MLBA", "Steppe", "#F5B041"),
            ],
        ),
        (
            "D_Americas_Admix_6src",
            "C4. Corridor D: Admixed Americas & Oceania",
            [
                ("Mod_Colombia_CLM", "Mod CLM (CO)"),
                ("Mod_PuertoRico_PUR", "Mod PUR (PR)"),
                ("Mod_Peru_PEL", "Mod PEL (PE)"),
                ("Anc_USA_CatoctinFurnace_1820CE", "Catoctin 1820 (US)"),
                ("Anc_PNG_SouthCoast_1430_1900CE", "PNG Nebira 1580*"),
                ("Anc_Marianas_Guam_Saipan_Latte", "Guam Latte 1430*"),
            ],
            [
                ("Anc_Colombia_Muisca_0_1450CE", "Muisca", "#1B9E77"),
                ("Anc_Peru_Andes_Ancient", "PeruAndes", "#2B8CBE"),
                ("Anc_Caribbean_Ceramic_Taino", "Taíno", "#74A9CF"),
                ("Anc_Mexico_Maya_ChichenItza", "Maya", "#A6BDDB"),
                ("Mod_Ref_IBS", "IBS/Eur", "#CBD5E0"),
                ("Mod_Nigeria_YRI", "YRI/Afr", "#D95F02"),
            ],
        ),
    ]

    for idx_c, (model, subtitle, targets, sources) in enumerate(c_specs):
        ax = fig.add_subplot(c_grid[idx_c, 0])
        ys = np.arange(len(targets))[::-1]
        for yi, (tkey, tlbl) in zip(ys, targets):
            if tkey in ("Anc_PNG_SouthCoast_1430_1900CE", "Anc_Marianas_Guam_Saipan_Latte"):
                w = nnls_rows[("D_Oceania_3src", tkey)]
                oc_srcs = [
                    ("Anc_Taiwan_IA_Hanben", "#1B9E77"),
                    ("Mod_PNG_Papuan", "#7570B3"),
                    ("Mod_Australia_Indigenous", "#E7298A"),
                ]
                left = 0.0
                for sk, sc in oc_srcs:
                    val = 100.0 * w.get(sk, 0.0)
                    ax.barh(yi, val, left=left, height=0.72, color=sc, edgecolor="white", linewidth=0.4)
                    if val >= 14:
                        short = "Hanben" if "Hanben" in sk else ("Papuan" if "Papuan" in sk else "Aus")
                        ax.text(left + val / 2, yi, f"{short} {val:.0f}%", ha="center", va="center", fontsize=6.2, color="white", fontweight="bold")
                    left += val
            else:
                w = nnls_rows[(model, tkey)]
                left = 0.0
                for sk, slbl, sc in sources:
                    val = 100.0 * w.get(sk, 0.0)
                    if val > 0.05:
                        ax.barh(yi, val, left=left, height=0.72, color=sc, edgecolor="white", linewidth=0.4)
                        if val >= 15:
                            txt_c = "#1A202C" if sc in ("#CBD5E0", "#F4D03F", "#A6BDDB", "#F5B041") else "white"
                            ax.text(left + val / 2, yi, f"{val:.0f}%", ha="center", va="center", fontsize=6.4, color=txt_c, fontweight="bold")
                        left += val
        ax.set_yticks(ys)
        ax.set_yticklabels([t[1] for t in targets], fontsize=7.1)
        ax.set_xlim(0, 100)
        if idx_c < 3:
            ax.set_xticklabels([])
            ax.tick_params(axis="x", length=0)
        else:
            ax.set_xlabel("Constrained TV-only NNLS Ancestry Proportion (%)  [*Oceania 3-src: Hanben / Papuan / Aus]", fontsize=7.8)
        ax.set_title(subtitle, loc="left", fontsize=8.0, fontweight="bold", pad=15, color="#2D3748")
        leg_handles = [mpatches.Patch(color=sc, label=slbl) for _, slbl, sc in sources]
        ax.legend(
            handles=leg_handles, loc="lower left", bbox_to_anchor=(-0.01, 0.99),
            ncol=len(sources), frameon=False, fontsize=6.3, handlelength=0.8, handletextpad=0.32, columnspacing=0.62,
        )
        if idx_c == 0:
            ax.text(0.0, 1.72, "C. Ancient-Anchored TV-Only NNLS Continuity Profiles (Module 1)",
                    transform=ax.transAxes, fontsize=10.5, fontweight="bold", color="#1A1F24")

    # =========================================================================
    # PANEL D: Naturally-Phased ROH-Anchored Haplotype Probing (Module 3C)
    # =========================================================================
    axD = fig.add_subplot(outer[1, 1])
    prof = [r for r in load_tsv("module3c_top_hits_2mb_profiles.tsv") if r["locus"] == "HuaqiaoNL26_chr20"]
    xs = np.array([float(r["mb_mid"]) for r in prof])
    y97 = np.array([float(r["target1_tv_oh_pct"]) for r in prof])
    y96 = np.array([float(r["target2_tv_oh_pct"]) for r in prof])
    y18 = np.array([float(r["extra_tv_oh_pct"]) for r in prof])
    ymed = np.array([float(r["corr_median_tv_oh_pct"]) for r in prof])
    yp05 = np.array([float(r["corr_p05_tv_oh_pct"]) for r in prof])

    # Shade official hapROH ROH block (9.14 - 22.33 Mb, 22.37 cM) and centromere gap (26.3-30.0 Mb)
    axD.axvspan(9.14, 22.33, color="#FEF3C7", alpha=0.80, zorder=0, label="HuaqiaoNL26 official hapROH ROH (22.4 cM)")
    axD.axvspan(26.3, 30.0, color="#E2E8F0", alpha=0.65, zorder=0)
    axD.text(28.15, 24.4, "cen", ha="center", va="top", fontsize=6.8, color="#718096", rotation=90)

    # Break lines across the chr20 centromere gap (xs gap > 2 Mb)
    def plot_gapped(x, y, **kw):
        m1 = x < 26.5
        m2 = x > 29.5
        lbl = kw.pop("label", None)
        axD.plot(x[m1], y[m1], label=lbl, **kw)
        axD.plot(x[m2], y[m2], **kw)

    m1 = xs < 26.5
    m2 = xs > 29.5
    axD.fill_between(xs[m1], yp05[m1], ymed[m1], color="#A0AEC0", alpha=0.28, zorder=1, label="735 East/SE Asian moderns (P5–median)")
    axD.fill_between(xs[m2], yp05[m2], ymed[m2], color="#A0AEC0", alpha=0.28, zorder=1)
    plot_gapped(xs, ymed, color="#4A5568", ls="--", lw=1.1, zorder=2, label="East/SE Asian median TV OH")
    plot_gapped(xs, y18, color="#B7950B", ls=":", lw=0.95, alpha=0.55, zorder=2, label="HuatuyanNL18 (1550 CE neighbor, diff. hap.)")
    plot_gapped(xs, y97, color="#1B9E77", lw=2.0, zorder=4, label="HGDP01197.DG (Miao): left 10 cM, #1/3,143")
    plot_gapped(xs, y96, color="#D95F02", lw=2.0, zorder=5, label="HGDP01196.DG (Miao): right 10 cM, #1/3,143")

    # Mark recombination handoff at ~15.8 Mb
    axD.axvline(15.8, color="#2D3748", ls="-.", lw=0.95, alpha=0.8, zorder=3)
    axD.annotate(
        "Recombination handoff (~15.8 Mb)\nTwo unrelated living Miao\n(HGDP01196×1197 TV OH = 3.8–4.6%)",
        xy=(15.8, 2.5), xytext=(31.2, 16.5),
        fontsize=7.2, color="#1A202C",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#CBD5E0", alpha=0.95),
        arrowprops=dict(arrowstyle="->", color="#2D3748", lw=0.9, connectionstyle="arc3,rad=0.14"),
        zorder=7,
    )
    axD.annotate(
        "0/251 TV OH (11–15 Mb)\nTop 3/3,143 all Miao",
        xy=(13.0, 0.2), xytext=(0.8, 21.0),
        fontsize=7.1, color="#0F6B50", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#F0FDF4", edgecolor="#1B9E77", lw=0.7),
        arrowprops=dict(arrowstyle="->", color="#1B9E77", lw=0.9),
        zorder=7,
    )
    axD.annotate(
        "0/298 TV OH (16–20 Mb)\n1/337 (0.30%) core vs #2 CDX 3.29%",
        xy=(18.0, 0.2), xytext=(31.2, 11.4),
        fontsize=7.1, color="#A84300", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#FFF7ED", edgecolor="#D95F02", lw=0.7),
        arrowprops=dict(arrowstyle="->", color="#D95F02", lw=0.9, connectionstyle="arc3,rad=-0.12"),
        zorder=7,
    )

    # Module 3C global specificity summary box (compact, clear of curves)
    axD.text(
        0.985, 0.025,
        "Module 3C Global Audit (136 ≥8 cM ROH blocks × 3,143 moderns = 427,448 probes):\n"
        "Only 3 strict zero-OH hits globally (all #1/3,143; 0 CEU FP across M3/3B/3C):\n"
        "• HuaqiaoNL26 (1505 CE GX) × 2 Miao halves (10 cM each)  • EPS001 (1491 CE BR) × Mayan chr8 (8 cM, 1/426)",
        transform=axD.transAxes, ha="right", va="bottom", fontsize=6.3,
        color="#1A202C",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F7FAFC", edgecolor="#A0AEC0", lw=0.75, alpha=0.96),
        zorder=7,
    )

    axD.set_xlim(0, 62)
    axD.set_ylim(-0.6, 26.0)
    axD.set_xlabel("Chromosome 20 Position (Mb; 2 Mb sliding windows, 1 Mb step)")
    axD.set_ylabel("Transversion Opposing-Homozygote Rate (%)")
    axD.set_title("D. ROH-Anchored Haplotype Probing: HuaqiaoNL26 (1505 CE) × Living Miao", loc="left", pad=8)
    axD.legend(loc="upper right", frameon=True, framealpha=0.93, edgecolor="#CBD5E0", fontsize=6.7, ncol=1)

    png_path = FIG_DIR / "study70_non_european_mesoscale.png"
    pdf_path = FIG_DIR / "study70_non_european_mesoscale.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    print(f"Wrote {png_path} and {pdf_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
