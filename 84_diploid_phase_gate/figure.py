"""Build the three-panel summary figure for Study 84 (figures/phase_gate.png)."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures" / "phase_gate.png"


def read_tsv(name):
    with (OUT / f"{name}.tsv").open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    FIG.parent.mkdir(parents=True, exist_ok=True)
    m1_g = {(r["depth"], r["panel"], int(r["shuffled"]), r["band"]): r for r in read_tsv("m1_genotype")}
    m1_p = {(r["depth"], r["panel"], int(r["shuffled"])): r for r in read_tsv("m1_phase")}
    m1_d = {(r["depth"], r["panel"], int(r["shuffled"])): r for r in read_tsv("m1_dst_shrinkage")}
    m1_s = {r["depth"]: r for r in read_tsv("m1_panel_stability")}
    m2_c = {(r["stratum"], r["depth"]): r for r in read_tsv("m2_calibration")}
    t_perf = {(r["view"], r["method"]): float(r["recall"]) * 100.0
              for r in read_tsv("transfer_performance") if r["target"] == "corridor" and r["history"] == "turnover"}

    depths = ["1allele", "0.5x", "1.0x", "2.0x", "4.0x"]
    xlabels = ["1-allele", "0.5x", "1.0x", "2.0x", "4.0x\n(M2: full)"]
    x = np.arange(len(depths))

    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
    })
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.1), constrained_layout=True)

    # --- Panel A: Genotypes saturate, single-sample phase plateaus ---
    ax = axes[0]
    g_m1 = [float(m1_g[(d, "include", 0, "common")]["geno_conc"]) * 100 for d in depths]
    g_m2 = [float(m2_c[("all", "full" if d == "4.0x" else d)]["dir_conc_inc"]) * 100 for d in depths]
    p_inc = [float(m1_p[(d, "include", 0)]["short_c_conc"]) * 100 for d in depths]
    p_om = [float(m1_p[(d, "omit", 0)]["short_c_conc"]) * 100 for d in depths]
    s_m1 = [float(m1_s[d]["inc_omit_dhet_conc"]) * 100 for d in depths]
    s_m2 = [float(m2_c[("all", "full" if d == "4.0x" else d)]["inc_omit_dhet_conc"]) * 100 for d in depths]

    ax.plot(x, g_m1, "o-", color="#1b4965", lw=2.0, label="M1 diploid genotype acc. (include)")
    ax.plot(x, g_m2, "s--", color="#5fa8d3", lw=1.6, label="M2 real ancient genotype acc. (DP≥8)")
    ax.plot(x, p_inc, "D-", color="#ca6702", lw=2.0, label="M1 short-pair phase vs truth (include)")
    ax.plot(x, p_om, "^--", color="#ae2012", lw=1.8, label="M1 short-pair phase vs truth (omit)")
    ax.plot(x, s_m1, "o-", color="#6c757d", lw=1.6, label="M1 include vs omit phase stability")
    ax.plot(x, s_m2, "X:", color="#212529", lw=2.0, ms=7, label="M2 real ancient include vs omit")
    ax.axhline(75.0, color="#ae2012", ls=":", lw=1.1, alpha=0.8)
    ax.text(0.05, 76.4, "Gate C3 floor (75%)", color="#ae2012", fontsize=8.5)
    ax.axhline(50.0, color="#adb5bd", ls="-", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(xlabels)
    ax.set_ylim(38, 103)
    ax.set_ylabel("Concordance (%)")
    ax.set_title("A. Diploid Genotypes vs. Short-Pair Phase")
    ax.legend(loc="lower right", fontsize=7.6, frameon=True, framealpha=0.95)
    ax.grid(axis="y", alpha=0.25)

    # --- Panel B: D_st correlation (phased vs unphased vs shuffle) ---
    ax = axes[1]
    r_ph_inc = [float(m1_d[(d, "include", 0)]["r_centered"]) for d in depths]
    r_un_inc = [float(m1_d[(d, "include", 0)]["r_unphased"]) for d in depths]
    r_ph_om = [float(m1_d[(d, "omit", 0)]["r_centered"]) for d in depths]
    r_un_om = [float(m1_d[(d, "omit", 0)]["r_unphased"]) for d in depths]

    ax.plot(x, r_un_inc, "s-", color="#1b4965", lw=2.0, label="Unphased diploid D_st (include)")
    ax.plot(x, r_ph_inc, "o--", color="#5fa8d3", lw=1.8, label="GLIMPSE2 phased D_st (include)")
    ax.plot(x, r_un_om, "s-", color="#2a9d8f", lw=2.0, label="Unphased diploid D_st (omit)")
    ax.plot(x, r_ph_om, "^--", color="#ae2012", lw=2.0, label="GLIMPSE2 phased D_st (omit)")
    ax.scatter([0, 3], [float(m1_d[("1allele", "include", 1)]["r_centered"]),
                        float(m1_d[("2.0x", "include", 1)]["r_centered"])],
               marker="x", s=55, color="#495057", zorder=5, label="Shuffled null (phased, include)")
    ax.scatter([0, 3], [float(m1_d[("1allele", "include", 1)]["r_unphased"]),
                        float(m1_d[("2.0x", "include", 1)]["r_unphased"])],
               marker="+", s=65, color="#868e96", zorder=5, label="Shuffled null (unphased, include)")
    ax.text(0.04, 0.45,
            "Donor reversals (2x → 4x):\nUnphased: 4 → 0 / 224\nPhased: 20 → 18 / 224",
            transform=ax.transAxes,
            bbox=dict(boxstyle="round,pad=0.35", fc="#fff8e7", ec="#ca6702", lw=0.9),
            fontsize=8.0, va="center")
    ax.set_xticks(x)
    ax.set_xticklabels(["1-allele", "0.5x", "1.0x", "2.0x", "4.0x"])
    ax.set_ylim(-0.04, 0.94)
    ax.set_ylabel("Correlation r with true centered D_st")
    ax.set_title("B. Short-Pair D_st Fidelity (0.06–0.44 cM)")
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, 0.16), fontsize=7.4, frameon=True, framealpha=0.95)
    ax.grid(axis="y", alpha=0.25)

    # --- Panel C: Study 82 corridor transfer decomposition (Track B) ---
    ax = axes[2]
    cats = ["1-allele\ninc", "1-allele\nomit", "1.0x\ninc", "1.0x\nomit", "2.0x\ninc", "2.0x\nomit", "4.0x\ninc", "4.0x\nomit", "True\nphase"]
    vkeys = [
        "geno_switch_shrink_1allele_include", "geno_switch_shrink_1allele_omit",
        "geno_switch_shrink_1.0x_include", "geno_switch_shrink_1.0x_omit",
        "geno_switch_shrink_2.0x_include", "geno_switch_shrink_2.0x_omit",
        "geno_switch_shrink_4.0x_include", "geno_switch_shrink_4.0x_omit",
        "true_phase",
    ]
    cx = np.arange(len(cats))
    sites = np.array([t_perf[(v, "sites")] for v in vkeys])
    phctl = np.array([t_perf[(v, "phase_control")] for v in vkeys])
    chg = np.array([t_perf[(v, "changing")] for v in vkeys])

    w = 0.62
    ax.bar(cx, sites, width=w, color="#ced4da", edgecolor="#495057", lw=0.7, label="Single-SNP sites")
    unph_gain = np.maximum(0.0, phctl - sites)
    ax.bar(cx, unph_gain, bottom=sites, width=w, color="#2a9d8f", edgecolor="#1b4965", lw=0.7,
           label="+ Unphased diploid covariance")
    ph_gain = chg - phctl
    pos_ph = np.maximum(0.0, ph_gain)
    ax.bar(cx, pos_ph, bottom=phctl, width=w, color="#e9a825", edgecolor="#9c6615", lw=0.7,
           label="+ Inferred phase (changing)")
    # Mark negative phase delta explicitly if any
    for i, delta in enumerate(ph_gain):
        if delta < 0:
            ax.plot([cx[i] - 0.25, cx[i] + 0.25], [chg[i], chg[i]], color="#ae2012", lw=2.2)
        ax.text(cx[i], max(chg[i], phctl[i]) + 1.2, f"{chg[i]:.0f}%", ha="center", va="bottom", fontsize=7.6)

    ax.set_xticks(cx)
    ax.set_xticklabels(cats, fontsize=8.0)
    ax.set_ylim(0, 102)
    ax.set_ylabel("True turnover corridors recovered (%)")
    ax.set_title("C. Study 82 Corridor Recovery (768 Networks, Track B)")
    ax.legend(loc="lower right", fontsize=7.8, frameon=True, framealpha=0.94)
    ax.grid(axis="y", alpha=0.25)

    fig.savefig(FIG, dpi=220)
    plt.close(fig)
    print("Wrote", FIG)


if __name__ == "__main__":
    main()
