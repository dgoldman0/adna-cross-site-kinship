"""Build four compact figures for Study 40 from tracked outputs/*.tsv."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True, parents=True)

plt.rcParams.update(
    {
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 7.8,
        "figure.dpi": 180,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)


def load(name):
    with (OUT / f"{name}.tsv").open(newline="", encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def fig1_separation_and_scaling():
    sep = load("separation_summary")
    timing = load("algorithm_timing")

    fig, axes = plt.subplots(2, 2, figsize=(11.0, 8.2))
    axA, axB, axC, axD = axes.ravel()

    # Panel A: combined MAP rate vs delta on PDS 10 cM across boundary topologies
    styles = {
        "drop_last": ("#1b6ca8", "o-", "drop_last (P0 retains D; identifiable at Δ=0)"),
        "opposite": ("#d95f02", "s-", "opposite (sibling XO; unidentifiable at Δ=0)"),
        "drop_p": ("#7570b3", "^--", "drop_p (P0 leaves; unidentifiable when switch outside)"),
    }
    for bk, (col, fmt, lbl) in styles.items():
        rows = sorted(
            [r for r in sep if r["layout"] == "PDS" and r["length"] == "10" and r["b_kind"] == bk],
            key=lambda r: float(r["target_delta_cm"]),
        )
        xs = [float(r["target_delta_cm"]) for r in rows]
        ys = [100.0 * float(r["sp_comb_map"]) for r in rows]
        axA.plot(xs, ys, fmt, color=col, lw=1.8, ms=5, label=lbl)
    axA.axvline(0.0, color="#666666", ls=":", lw=1.0)
    axA.set_title("A. Combined-event detection vs. separation (PDS, 10 cM)")
    axA.set_xlabel("Event separation Δ = s − b (cM)")
    axA.set_ylabel("Classified as combined (%)")
    axA.set_ylim(-3, 106)
    axA.legend(loc="center left", bbox_to_anchor=(0.01, 0.22), frameon=True, facecolor="white", framealpha=0.9, edgecolor="none", fontsize=7.2)
    axA.grid(alpha=0.22)

    # Panel B: Boundary localization (<=0.5 cM) vs delta on PDS 10 cM (opposite & drop_last)
    for bk, ls, tag in (("opposite", "-", "opposite"), ("drop_last", "--", "drop_last")):
        rows = sorted(
            [r for r in sep if r["layout"] == "PDS" and r["length"] == "10" and r["b_kind"] == bk],
            key=lambda r: float(r["target_delta_cm"]),
        )
        xs = [float(r["target_delta_cm"]) for r in rows]
        axB.plot(xs, [100.0 * float(r["b_sp_ok05"]) for r in rows], ls, marker="o", ms=4.5, lw=1.8,
                 color="#1b6ca8" if bk == "opposite" else "#2a9d8f", label=f"sumprod ({tag})")
        axB.plot(xs, [100.0 * float(r["b_s39_ok05"]) for r in rows], ls, marker="x", ms=5, lw=1.5,
                 color="#c0392b" if bk == "opposite" else "#e67e22", label=f"Study 39 ({tag})")
    axB.axvline(0.0, color="#666666", ls=":", lw=1.0)
    axB.set_title("B. Boundary recovery ≤ 0.5 cM vs. separation (PDS, 10 cM)")
    axB.set_xlabel("Event separation Δ = s − b (cM)")
    axB.set_ylabel("Boundary within 0.5 cM (%)")
    axB.set_ylim(-3, 106)
    axB.legend(loc="center left", bbox_to_anchor=(0.01, 0.36), frameon=True, facecolor="white", framealpha=0.92, edgecolor="none", fontsize=7.4)
    axB.grid(alpha=0.22)

    # Panel C: Switch localization & ordering accuracy on PDS 10 cM
    for bk, col, mk in (("drop_last", "#1b6ca8", "o"), ("opposite", "#d95f02", "s")):
        rows = sorted(
            [r for r in sep if r["layout"] == "PDS" and r["length"] == "10" and r["b_kind"] == bk],
            key=lambda r: float(r["target_delta_cm"]),
        )
        xs = [float(r["target_delta_cm"]) for r in rows]
        axC.plot(xs, [100.0 * float(r["s_sp_ok05"]) for r in rows], "-", marker=mk, ms=4.5, lw=1.8,
                 color=col, label=f"Switch ≤ 0.5 cM ({bk})")
        xs_o = [float(r["target_delta_cm"]) for r in rows if r["ord_acc"] != "NA"]
        ys_o = [100.0 * float(r["ord_acc"]) for r in rows if r["ord_acc"] != "NA"]
        axC.plot(xs_o, ys_o, ":", marker=mk, ms=4.0, lw=1.4, color=col, alpha=0.8,
                 label=f"Ordering accuracy ({bk})")
    axC.axvline(0.0, color="#666666", ls=":", lw=1.0)
    axC.set_title("C. Switch localization & event ordering (PDS, 10 cM)")
    axC.set_xlabel("Event separation Δ = s − b (cM)")
    axC.set_ylabel("Accuracy (%)")
    axC.set_ylim(-3, 106)
    axC.legend(loc="lower left", bbox_to_anchor=(0.01, 0.14), frameon=True, facecolor="white", framealpha=0.92, edgecolor="none", fontsize=7.2)
    axC.grid(alpha=0.22)

    # Panel D: Algorithmic runtime scaling (PDDS & PDS)
    for lay, ls in (("PDS", "-"), ("PDDS", "--")):
        rows = sorted([r for r in timing if r["layout"] == lay], key=lambda r: int(r["bins"]))
        bs = [int(r["bins"]) for r in rows]
        axD.loglog(bs, [float(r["enum_ms"]) for r in rows], ls, marker="x", color="#c0392b", lw=1.7,
                   label=f"enum O(B²S) ({lay})")
        axD.loglog(bs, [float(r["fhmm_ms"]) for r in rows], ls, marker="^", color="#7570b3", lw=1.5,
                   label=f"fhmm O(BS) ({lay})")
        axD.loglog(bs, [float(r["sumprod_ms"]) for r in rows], ls, marker="o", color="#1b6ca8", lw=1.7,
                   label=f"sumprod O(BS) ({lay})")
        axD.loglog(bs, [float(r["viterbi_ms"]) for r in rows], ls, marker="s", color="#2a9d8f", lw=1.5,
                   label=f"viterbi O(BS) ({lay})")
    axD.set_title("D. Single-view runtime scaling vs. bin count B")
    axD.set_xlabel("Number of bins B (0.125 cM spacing)")
    axD.set_ylabel("Wall time per view (ms, log scale)")
    axD.set_xticks([8, 20, 40, 80, 160])
    axD.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    axD.legend(loc="upper left", ncol=2, fontsize=6.8, frameon=False)
    axD.grid(True, which="both", alpha=0.22)

    fig.tight_layout()
    fig.savefig(FIG / "separation_identifiability.png", bbox_inches="tight")
    plt.close(fig)


def fig2_classification_calibration_stress():
    conf = load("confusion")
    rel = load("reliability_bins")
    uc = load("uncertainty_calibration")
    wh = load("whole_interval")
    st = load("stress_summary")

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.6))
    axA, axB, axC, axD = axes.ravel()

    # Panel A: Normalized 5-class + unresolved confusion matrix (PDS 10 cM, identifiable, call)
    truth_order = ["continuous", "phase_error", "genuine_boundary", "combined", "background_subgroup"]
    pred_order = truth_order + ["unresolved"]
    short_t = ["Cont.", "Phase", "Bound.", "Comb.", "Bg/Sub"]
    short_p = short_t + ["Unres."]
    sub = {
        r["truth_class"]: r
        for r in conf
        if r["subset"] == "identifiable" and r["mode"] == "call" and r["layout"] == "PDS" and r["length"] == "10"
    }
    mat = np.zeros((5, 6))
    for i, tc in enumerate(truth_order):
        n = float(sub[tc]["n"])
        for j, pc in enumerate(pred_order):
            mat[i, j] = 100.0 * float(sub[tc]["pred_" + pc]) / n
    im = axA.imshow(mat, cmap="Blues", vmin=0, vmax=100, aspect="auto")
    axA.set_xticks(range(6))
    axA.set_xticklabels(short_p)
    axA.set_yticks(range(5))
    axA.set_yticklabels(short_t)
    for i in range(5):
        for j in range(6):
            val = mat[i, j]
            if val >= 0.05 or i == j:
                axA.text(j, i, f"{val:.1f}%", ha="center", va="center",
                         color="white" if val > 55 else "black", fontsize=7.5)
    axA.set_title("A. 5-class + unresolved confusion (PDS, 10 cM, identifiable)")
    axA.set_xlabel("Predicted event class")
    axA.set_ylabel("True simulated class")

    # Panel B: Reliability diagram (calibrated tau vs raw tau=1) on PDS and PDDS
    axB.plot([0, 1], [0, 1], "k--", lw=1.0, alpha=0.6, label="Ideal calibration")
    uc_map = {(r["layout"], r["length"], r["variant"]): float(r["ece"]) for r in uc}
    for lay, var, col, fmt, lbl in (
        ("PDS", "calibrated", "#1b6ca8", "o-", f"PDS calibrated τ=0.5 (ECE 0.024/0.031)"),
        ("PDS", "raw_tau1", "#1b6ca8", "o:", "PDS raw τ=1.0"),
        ("PDDS", "calibrated", "#d95f02", "s-", f"PDDS calibrated τ=0.5 (ECE 0.007/0.013)"),
        ("PDDS", "raw_tau1", "#d95f02", "s:", "PDDS raw τ=1.0"),
    ):
        rows = [r for r in rel if r["layout"] == lay and r["variant"] == var and int(r["n"]) >= 25]
        xs = [float(r["mean_conf"]) for r in rows]
        ys = [float(r["emp_acc"]) for r in rows]
        axB.plot(xs, ys, fmt, color=col, lw=1.6, ms=4.5, label=lbl)
    axB.set_title("B. Posterior confidence calibration (held-out chr20)")
    axB.set_xlabel("Mean predicted top-class probability")
    axB.set_ylabel("Empirical accuracy")
    axB.set_xlim(0.35, 1.02)
    axB.set_ylim(0.35, 1.02)
    axB.legend(loc="lower right", frameon=False, fontsize=7.2)
    axB.grid(alpha=0.22)

    # Panel C: Whole-interval recall across layouts & lengths (sumprod vs Study 39 phase vs unordered)
    cells = [
        ("PDS", "5"), ("PSS", "5"), ("PDDS", "5"), ("PPS", "5"),
        ("PDS", "10"), ("PSS", "10"), ("PDDS", "10"), ("PPS", "10"),
    ]
    x = np.arange(len(cells))
    w = 0.25
    wh_idx = {(r["layout"], r["length"], r["method"]): r for r in wh}
    for off, m, col, lbl in (
        (-w, "sumprod", "#1b6ca8", "Study 40 sumprod"),
        (0.0, "s39_phase", "#d95f02", "Study 39 phase"),
        (w, "s39_unordered", "#7f8c8d", "Study 39 unordered"),
    ):
        vals = [100.0 * float(wh_idx[(lay, ln, m)]["recall"]) for lay, ln in cells]
        axC.bar(x + off, vals, width=w, color=col, alpha=0.88, label=lbl)
    axC.set_xticks(x)
    axC.set_xticklabels([f"{l}\n{w}cM" for l, w in cells], fontsize=7.5)
    axC.set_ylabel("Whole-interval recall (%)")
    axC.set_ylim(0, 118)
    axC.set_title("C. Full-interval recovery at calibrated ≤5% FDF cutoffs")
    axC.legend(loc="upper center", ncol=3, frameon=False, fontsize=7.4)
    axC.grid(axis="y", alpha=0.22)

    # Panel D: Stress & sensitivity sweep (PDS 10 cM & 5 cM)
    stress_order = [
        "ordinary", "err02", "ref_shifted", "cov55", "s39_combined",
        "ref_distant", "err05", "dens05", "cov30", "dens10", "severe",
    ]
    st_idx = {(r["stress"], r["layout"], r["length"]): r for r in st}
    xs = np.arange(len(stress_order))
    for ln, col, ls in (("10", "#1b6ca8", "-"), ("5", "#d95f02", "--")):
        acc = [100.0 * float(st_idx[(s, "PDS", ln)]["sp_call_acc_res"]) for s in stress_order]
        b05 = [100.0 * float(st_idx[(s, "PDS", ln)]["b_sp_ok05"]) for s in stress_order]
        axD.plot(xs, acc, ls, marker="o", ms=4, color=col, lw=1.7, label=f"PDS {ln}cM resolved acc")
        axD.plot(xs, b05, ls, marker="^", ms=4, color=col, lw=1.3, alpha=0.65, label=f"PDS {ln}cM boundary ≤0.5cM")
    axD.set_xticks(xs)
    axD.set_xticklabels(
        ["ord", "err2%", "ref50", "cov55", "s39cmb", "ref100", "err5%", "0.05cM", "cov30", "0.10cM", "severe"],
        rotation=35, ha="right", fontsize=7.5,
    )
    axD.set_ylabel("Performance (%)")
    axD.set_ylim(0, 105)
    axD.set_title("D. Stress sensitivity (coverage, error, reference, density)")
    axD.legend(loc="lower left", ncol=2, fontsize=7.0, frameon=False)
    axD.grid(alpha=0.22)

    fig.tight_layout()
    fig.savefig(FIG / "classification_calibration.png", bbox_inches="tight")
    plt.close(fig)


def fig3_empirical_families():
    xo = load("emp_crossover_summary")
    anc = load("emp_ancibd_comparison")
    tr = load("emp_transmission_summary")

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.3))
    axA, axB, axC = axes

    # Panel A: 1000G chr20 real nuclear crossovers (PDS 5 & 10 cM)
    conds = ["natural", "switch_far", "switch_near", "switch_coinc"]
    lbls = ["Natural\n(boundary)", "+Switch\n1.5 cM", "+Switch\n0.5 cM", "+Switch\n0.0 cM"]
    xo_idx = {
        (r["source"], r["layout"], r["length"], r["condition"]): r
        for r in xo
        if r["source"] == "1000G_nuclear_xo"
    }
    xs = np.arange(len(conds))
    w = 0.20
    axA.bar(xs - 1.5 * w, [100.0 * float(xo_idx[("1000G_nuclear_xo", "PDS", "5", c)]["sp_b_ok05"]) for c in conds],
            width=w, color="#1b6ca8", label="sumprod 5 cM")
    axA.bar(xs - 0.5 * w, [100.0 * float(xo_idx[("1000G_nuclear_xo", "PDS", "5", c)]["s39_b_ok05"]) for c in conds],
            width=w, color="#9ecae1", label="Study 39 5 cM")
    axA.bar(xs + 0.5 * w, [100.0 * float(xo_idx[("1000G_nuclear_xo", "PDS", "10", c)]["sp_b_ok05"]) for c in conds],
            width=w, color="#d95f02", label="sumprod 10 cM")
    axA.bar(xs + 1.5 * w, [100.0 * float(xo_idx[("1000G_nuclear_xo", "PDS", "10", c)]["s39_b_ok05"]) for c in conds],
            width=w, color="#fdae6b", label="Study 39 10 cM")
    axA.set_xticks(xs)
    axA.set_xticklabels(lbls, fontsize=8)
    axA.set_ylabel("Crossover localized ≤ 0.5 cM (%)")
    axA.set_ylim(0, 118)
    axA.set_title("A. Real 1000G chr20 crossovers (PDS)")
    axA.legend(loc="upper center", ncol=2, fontsize=7.2, frameon=False)
    axA.grid(axis="y", alpha=0.22)

    # Panel B: External ancIBD vs Study 40 sumprod absolute error on real chr20 crossovers
    vis = [r for r in anc if r["ancibd_visible"] == "1"]
    invis = [r for r in anc if r["ancibd_visible"] == "0"]
    axB.scatter(
        [float(r["ancibd_err_cm"]) for r in vis],
        [float(r["sp_err_cm"]) for r in vis],
        c="#1b6ca8", s=45, edgecolor="white", lw=0.6, zorder=3,
        label=f"IBD0↔IBD1 visible to ancIBD (n={len(vis)})",
    )
    # Plot IBD1<->IBD2 crossovers along right margin showing ancIBD cannot detect them
    y_inv = [float(r["sp_err_cm"]) for r in invis]
    axB.scatter(
        [1.92] * len(y_inv), y_inv,
        c="#d95f02", marker="D", s=42, edgecolor="white", lw=0.6, zorder=3,
        label=f"IBD1↔IBD2 (unseen by 5-state ancIBD, n={len(invis)})",
    )
    axB.axvline(0.5, color="#888888", ls=":", lw=1.0)
    axB.axhline(0.5, color="#888888", ls=":", lw=1.0)
    axB.axvline(1.85, color="#bbbbbb", ls="--", lw=0.9)
    axB.text(1.92, 0.96, "unseen\nby ancIBD", ha="center", va="top", fontsize=6.8, color="#d95f02")
    axB.set_xlim(-0.05, 2.08)
    axB.set_ylim(-0.04, 1.05)
    axB.set_xlabel("ancIBD endpoint error vs. Mendelian bracket (cM)")
    axB.set_ylabel("Study 40 sumprod error (cM)")
    axB.set_title("B. External ancIBD vs. sumprod (chr20, 5 cM)")
    axB.legend(loc="upper center", fontsize=6.8, frameon=False)
    axB.grid(alpha=0.22)

    # Panel C: Withheld-allele transmission accuracy (1000G chr20 & Västerhus GLIMPSE2)
    tr_idx = {(r["source"], r["layout"], r["length"], r["condition"], r["view"]): r for r in tr}
    groups = [
        ("1000G\nPDS 5\n(ord)", ("1000G_nuclear", "PDS", "5", "ordinary", "all")),
        ("1000G\nPDS 10\n(exch)", ("1000G_nuclear", "PDS", "10", "exchange", "all")),
        ("1000G\nPPS 10\n(exch)", ("1000G_nuclear", "PPS", "10", "exchange", "all")),
        ("1000G\nPSS 10\n(exch)", ("1000G_nuclear", "PSS", "10", "exchange", "all")),
        ("Västerhus\nPDS 5\n(GLIMPSE)", ("Vasterhus_ancient", "PDS", "5", "natural_glimpse", "all")),
        ("Västerhus\nPDS 10\n(GLIMPSE)", ("Vasterhus_ancient", "PDS", "10", "natural_glimpse", "all")),
    ]
    xs = np.arange(len(groups))
    w = 0.26
    axC.bar(xs - w, [100.0 * float(tr_idx[k]["fh_acc"]) for _, k in groups], width=w, color="#7570b3", label="FHMM (multi-switch)")
    axC.bar(xs, [100.0 * float(tr_idx[k]["sp_acc"]) for _, k in groups], width=w, color="#1b6ca8", label="sumprod (1-switch)")
    axC.bar(xs + w, [100.0 * float(tr_idx[k]["s39_acc"]) for _, k in groups], width=w, color="#d95f02", label="Study 39")
    axC.set_xticks(xs)
    axC.set_xticklabels([g[0] for g in groups], fontsize=7.0)
    axC.set_ylabel("Withheld-allele accuracy (%)")
    axC.set_ylim(65, 104)
    axC.set_title("C. Real-family allele readout (pedigree-free vs. 1000G)")
    axC.legend(loc="upper right", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.9, edgecolor="none")
    axC.grid(axis="y", alpha=0.22)

    fig.tight_layout()
    fig.savefig(FIG / "empirical_families.png", bbox_inches="tight")
    plt.close(fig)


def fig4_tarrega_profiles():
    prof = load("tarrega_profiles")
    summ = {
        (r["case"], r["span"]): r
        for r in load("tarrega_summary")
    }

    panels = [
        ("L1", "primary", "L1 primary (chr2, HG01191/ItalyJew7/Morocco_Jew_14/ROQ2)"),
        ("L2a", "primary", "L2a primary (chr1, HG01174/ROQ2/ROQ13; related burials)"),
        ("L2b", "primary", "L2b primary (chr1, HG01070/ROQ2/ROQ13; switch near 208.7 cM)"),
        ("L3", "primary", "L3 primary (chr3, HG01979/sephardic6tur/ROQ2; wide span)"),
        ("L3", "interior", "L3 interior (chr3, trimmed span)"),
        ("L4", "primary", "L4 primary (chr7, HG01136/sephardic10tur/ROQ3; wide span)"),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(13.2, 6.8))
    for ax, (case, span, title) in zip(axes.ravel(), panels):
        rows = sorted(
            [r for r in prof if r["case"] == case and r["span"] == span],
            key=lambda r: int(r["bin_idx"]),
        )
        mids = [0.5 * (float(r["cm_lo"]) + float(r["cm_hi"])) for r in rows]
        sp_c = [float(r["sp_p_common"]) for r in rows]
        sp_o = [float(r["sp_p_col0"]) for r in rows]
        fh_c = [float(r["fh_p_common"]) for r in rows]
        ax.plot(mids, sp_c, "-", color="#1b6ca8", lw=2.0, label="P(common) sumprod")
        ax.plot(mids, fh_c, "--", color="#7570b3", lw=1.4, alpha=0.85, label="P(common) FHMM")
        ax.plot(mids, sp_o, "-", color="#d95f02", lw=1.7, label="P(col 0 = A) sumprod")
        s = summ[(case, span)]
        ax.set_title(title, fontsize=8.5)
        ax.set_xlabel("Genetic position (cM, GRCh37)")
        ax.set_ylabel("Posterior probability")
        ax.set_ylim(-0.05, 1.12)
        annot = (
            f"merged EUR: {s['merged_eur_diag']}\n"
            f"cont={float(s['merged_eur_p_cont']):.2f} ph={float(s['merged_eur_p_phase']):.2f} "
            f"bd={float(s['merged_eur_p_bound']):.2f} cb={float(s['merged_eur_p_comb']):.2f}"
        )
        ax.text(0.03, 0.14, annot, transform=ax.transAxes, fontsize=7.0,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc", alpha=0.92))
        ax.grid(alpha=0.22)
    axes[0, 0].legend(loc="center left", fontsize=7.0, frameon=True, framealpha=0.85)
    fig.suptitle(
        "Unresolved historical Tàrrega challenges — fine-grid (0.125 cM) diagnostic profiles (merged libraries, EUR reference; no ground truth assumed)",
        fontsize=10, y=1.01,
    )
    fig.tight_layout()
    fig.savefig(FIG / "tarrega_profiles.png", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    fig1_separation_and_scaling()
    fig2_classification_calibration_stress()
    fig3_empirical_families()
    fig4_tarrega_profiles()
    print("Generated 4 figures in", FIG)
