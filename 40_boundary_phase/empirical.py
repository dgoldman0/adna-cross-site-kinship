"""Empirical family validation (1000G chr20 nuclear/3-gen/half-sib, Västerhus, ancIBD).

Uses strictly separated marker buckets (hashed(pos) % 5):
  - Buckets 0, 1: Unphased Mendelian transmission and crossover labeling (phase-free)
  - Bucket 2:     Withheld-allele reconstruction evaluation
  - Buckets 3, 4: Factored model and unchanged Study 39 inference
"""
import argparse
import importlib.util
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
STUDY38 = ROOT.parent / "38_shared_copy"
STUDY39 = ROOT.parent / "39_phased_copy"

from panel import (  # noqa: E402
    BIN_CM,
    LENGTHS,
    SEED,
    Panel,
    frequency,
    group_ids,
    hashed,
    label,
    one,
    read,
    require,
    save,
    thin_indices,
    transmitted,
)
from model import allele_metrics, classify_event, factored_model  # noqa: E402


def _load_s39():
    spec = importlib.util.spec_from_file_location("s39_model_emp", STUDY39 / "model.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


S39 = _load_s39()


def _fmt(v):
    if v is None or (isinstance(v, float) and (math.isnan(v) or math.isinf(v))):
        return "NA"
    return round(float(v), 6)


def _encode_p(h_mat, x, switch_frac):
    if switch_frac is None or switch_frac >= 1.0 or switch_frac <= 0.0:
        return 2 * h_mat[:, 0] + h_mat[:, 1]
    return np.where(x >= switch_frac, h_mat[:, 0] + 2 * h_mat[:, 1], 2 * h_mat[:, 0] + h_mat[:, 1])


def _s39_compare(layout, y, f, tv, x):
    if layout == "PPS":
        yc = y.copy()
        yc[:, 1] = np.where(y[:, 1] >= 0, (y[:, 1] // 2) + (y[:, 1] % 2), -1)
        return S39.model("PDS").compare(yc, f, tv, x)
    return S39.model(layout).compare(y, f, tv, x)


def _find_mendelian_crossovers(cm_anc, eq_flags, min_flank_cm=2.5, min_sites_flank=12):
    """Detect clean Mendelian state transitions along a chromosome strictly without phase.

    cm_anc: sorted genetic positions (cM) of informative Mendelian anchor markers
    eq_flags: boolean array (True = same/shared state, False = opposite/unshared state)
    Returns list of dicts with transition bracket [lo_cm, hi_cm], midpoint, and left/right states.
    """
    n = len(cm_anc)
    if n < 2 * min_sites_flank:
        return []
    # Find optimal single-change cuts in a sliding 6 cM window, then merge nearby detections
    crossovers = []
    step = 0.5
    pos = float(cm_anc[0]) + min_flank_cm
    end = float(cm_anc[-1]) - min_flank_cm
    raw = []
    while pos <= end:
        l_mask = (cm_anc >= pos - min_flank_cm) & (cm_anc < pos)
        r_mask = (cm_anc >= pos) & (cm_anc <= pos + min_flank_cm)
        nl, nr = int(l_mask.sum()), int(r_mask.sum())
        if nl >= min_sites_flank and nr >= min_sites_flank:
            pl = float(eq_flags[l_mask].mean())
            pr = float(eq_flags[r_mask].mean())
            if (pl >= 0.95 and pr <= 0.05) or (pl <= 0.05 and pr >= 0.95):
                raw.append((pos, pl >= 0.95))
        pos += step
    if not raw:
        return []
    # Cluster contiguous candidate positions within 3.0 cM into distinct crossover events
    clusters = [[raw[0]]]
    for item in raw[1:]:
        if item[0] - clusters[-1][-1][0] <= 3.0 and item[1] == clusters[-1][-1][1]:
            clusters[-1].append(item)
        else:
            clusters.append([item])
    for cl in clusters:
        mid_est = float(np.mean([p for p, _ in cl]))
        left_is_shared = cl[0][1]
        # Refine exact Mendelian bracket on informative markers within +/- 2.5 cM of mid_est
        loc = np.flatnonzero((cm_anc >= mid_est - 2.5) & (cm_anc <= mid_est + 2.5))
        if len(loc) < 10:
            continue
        vals = eq_flags[loc].astype(int)
        # Maximize matches with left_is_shared on left and ~left_is_shared on right
        target_l = 1 if left_is_shared else 0
        # Prefix score of matching target_l on [0..k) and (1-target_l) on [k..m)
        m_len = len(vals)
        pref_l = np.r_[0, np.cumsum(vals == target_l)]
        suff_r = np.r_[np.cumsum((vals == (1 - target_l))[::-1])[::-1], 0]
        scores = pref_l + suff_r
        best = int(np.max(scores))
        if best / m_len < 0.95:
            continue
        tied = np.flatnonzero(scores == best)
        i_lo = max(0, int(tied[0]) - 1)
        i_hi = min(m_len - 1, int(tied[-1]))
        lo_cm = float(cm_anc[loc[i_lo]])
        hi_cm = float(cm_anc[loc[i_hi]])
        if hi_cm - lo_cm > 1.5:
            continue
        crossovers.append(
            dict(
                lo_cm=lo_cm,
                hi_cm=hi_cm,
                mid_cm=0.5 * (lo_cm + hi_cm),
                side="left" if left_is_shared else "right",
                n_loc=int(m_len),
                purity=round(best / m_len, 5),
            )
        )
    return crossovers


def _score_emp_window(layout, y, f, tv, x, span_cm, params):
    m = factored_model(layout)
    n_bins = max(16, int(round(span_cm / BIN_CM)))
    tau = float(params["tau"])
    pen_b, pen_s = float(params["pen_b"]), float(params["pen_s"])
    rho_z, rho_phi = float(params["rho_z"]), float(params["rho_phi"])
    tc, ttv = float(params["theta_conf"]), float(params["theta_tv"])

    counts, elig, E = m.evidence(y, f, tv, x, n_bins)
    E_all = E[0] + E[1]
    sp_all = m.sumprod(E_all, span_cm, tau=tau, need_per_bin=True)
    sp_ts = m.sumprod(E[0], span_cm, tau=tau)
    sp_tv = m.sumprod(E[1], span_cm, tau=tau)
    vt_all = m.viterbi_dp(E_all, span_cm, pen_b=pen_b, pen_s=pen_s, tau=tau)
    vt_ts = m.viterbi_dp(E[0], span_cm, pen_b=pen_b, pen_s=pen_s, tau=tau)
    vt_tv = m.viterbi_dp(E[1], span_cm, pen_b=pen_b, pen_s=pen_s, tau=tau)
    fh_all = m.fhmm(E_all, span_cm, rho_z=rho_z, rho_phi=rho_phi, tau=tau)
    fh_ts = m.fhmm(E[0], span_cm, rho_z=rho_z, rho_phi=rho_phi, tau=tau)
    fh_tv = m.fhmm(E[1], span_cm, rho_z=rho_z, rho_phi=rho_phi, tau=tau)
    s39_rec, _ = _s39_compare(layout, y, f, tv, x)
    sp_call = classify_event(sp_all["post"], sp_ts["post"], sp_tv["post"], elig, tc, ttv)
    fh_call = classify_event(fh_all["post"], fh_ts["post"], fh_tv["post"], elig, tc, ttv)

    rec = dict(
        ts=int(counts[0].sum()),
        tv=int(counts[1].sum()),
        eligible=int(elig),
        sumprod=_fmt(min(sp_ts["full_margin"], sp_tv["full_margin"])) if elig else "NA",
        viterbi=_fmt(min(vt_ts["full_margin"], vt_tv["full_margin"])) if elig else "NA",
        fhmm=_fmt(min(fh_ts["full_margin"], fh_tv["full_margin"])) if elig else "NA",
        s39_phase=s39_rec["phase"],
        s39_fixed=s39_rec["fixed"],
        s39_unordered=s39_rec["unordered"],
        sp_map=sp_all["map_class"],
        sp_call=sp_call,
        sp_prob=_fmt(sp_all["map_prob"]),
        sp_p_cont=_fmt(sp_all["post"]["continuous"]),
        sp_p_phase=_fmt(sp_all["post"]["phase_error"]),
        sp_p_bound=_fmt(sp_all["post"]["genuine_boundary"]),
        sp_p_comb=_fmt(sp_all["post"]["combined"]),
        sp_p_bg=_fmt(sp_all["post"]["background_subgroup"]),
        vt_map=vt_all["map_class"],
        fh_map=fh_all["map_class"],
        fh_call=fh_call,
        sp_side="left" if sp_all["p_left_any"] >= 0.5 else "right",
        sp_b_map=_fmt(sp_all["b_any"]["map_cm"]),
        sp_b_lo=_fmt(sp_all["b_any"]["ci_lo"]),
        sp_b_hi=_fmt(sp_all["b_any"]["ci_hi"]),
        sp_s_map=_fmt(sp_all["s_any"]["map_cm"]),
        sp_s_lo=_fmt(sp_all["s_any"]["ci_lo"]),
        sp_s_hi=_fmt(sp_all["s_any"]["ci_hi"]),
        fh_b_map=_fmt(fh_all["b_any"]["map_cm"]),
        fh_s_map=_fmt(fh_all["s_any"]["map_cm"]),
        s39_pooled=s39_rec["pooled"],
        s39_cut=s39_rec["cut"],
        s39_alt=s39_rec["alt"],
        s39_altcut=s39_rec["altcut"],
    )
    return rec, sp_all, fh_all, s39_rec


def run_1000g_families(a, panel, params):
    """Run nuclear sibling, 3-generation, half-sibling, crossover, and parental control checks."""
    groups = group_ids(panel.families)
    refs = {
        k: frequency(
            panel.h,
            [panel.idx[p] for p in panel.eligible if k == "pool" or panel.pops[p][1] == k],
        )
        for k in ("pool", "EUR", "EAS", "SAS", "AFR", "AMR")
    }
    pos = panel.meta["pos"]
    cm = panel.meta["cm"]
    tv = panel.meta["tv"]
    bucket = hashed(pos) % 5
    anc_all = np.flatnonzero(bucket < 2)
    held_all = np.flatnonzero(bucket == 2)
    det_all = thin_indices(pos, cm, tv, 0.01)

    grid_rows, xo_rows, ctrl_rows, trans_rows, fam_meta = [], [], [], [], []

    # --- 1. 597 parental controls (child in P, parents in D and S) ---
    for unit, (parents, kids) in enumerate(panel.families.items(), 1):
        persons = list(parents) + kids
        areas = {panel.pops[x][1] for x in persons if x in panel.pops}
        area = areas.pop() if len(areas) == 1 else "pool"
        freq = refs[area]
        h = panel.h[:, [panel.idx[x] for x in persons]]
        g = h.sum(axis=2, dtype=np.int8)
        meta = dict(family=groups[parents], unit=unit, reference=area)

        for length in LENGTHS:
            rng = np.random.default_rng([SEED, 701, unit, length])
            wins = panel.win[length]
            start, ix, _, _, _ = wins[rng.integers(len(wins))]
            x = (cm[ix] - start) / float(length)
            first = unit % 2
            y = np.column_stack((_encode_p(h[ix, 2], x, None), g[ix, first], one(g[ix, 1 - first], rng, 0.8)))
            rec, _, _, _ = _score_emp_window("PDS", y, freq[ix], tv[ix], x, length, params["PDS"])
            ctrl_rows.append(
                dict(**meta, length=length, layout="PDS", start=start, diploid=("father", "mother")[first], **rec)
            )

        # --- 2. Five two-child nuclear families ---
        if len(kids) != 2:
            continue
        fam_meta.append(
            dict(
                kind="nuclear_2child",
                family=groups[parents],
                unit=unit,
                reference=area,
                focal=f"{parents[0]}/{parents[1]}",
                partners=f"{kids[0]},{kids[1]}",
            )
        )
        masked = one(g[:, 2:], np.random.default_rng([SEED, 702, unit]), 0.8)
        for arm in (0, 1):
            # 2a. Nonoverlapping 5 and 10 cM grid windows
            for length in LENGTHS:
                for start, ix, _, anc, held in panel.win[length]:
                    truth = label(g[anc][:, [arm, 1 - arm, 2, 3]], cm[anc] < start + length / 2.0)
                    t_chk, err_chk = transmitted(g[held, 3], g[held, 1 - arm])
                    x = (cm[ix] - start) / float(length)
                    z = (cm[held] - start) / float(length)
                    sw_cut = float(np.random.default_rng([SEED, 703, unit, arm, start, length]).uniform(0.30, 0.70))
                    for layout in ("PDS", "PSS", "PPS"):
                        if layout == "PDS":
                            col1_ix, col1_h = g[ix, 2], g[held, 2]
                        elif layout == "PSS":
                            col1_ix, col1_h = masked[ix, 0], masked[held, 0]
                        else:
                            col1_ix = _encode_p(h[ix, 2], x, None)
                            col1_h = _encode_p(h[held, 2], z, None)
                        for cond, sw in (("ordinary", None), ("exchange", sw_cut)):
                            y = np.column_stack((_encode_p(h[ix, arm], x, sw), col1_ix, masked[ix, 1]))
                            rec, sp_all, fh_all, s39_rec = _score_emp_window(
                                layout, y, freq[ix], tv[ix], x, length, params[layout]
                            )
                            key = dict(
                                source="1000G_nuclear",
                                family=groups[parents],
                                unit=unit,
                                reference=area,
                                chrom=20,
                                length=length,
                                start=start,
                                parent=("father", "mother")[arm],
                                layout=layout,
                                condition=cond,
                            )
                            grid_rows.append(
                                dict(
                                    **key,
                                    **truth,
                                    check_errors=int(err_chk.sum()),
                                    switch_cm=_fmt(sw * length if sw is not None else float("nan")),
                                    **rec,
                                )
                            )
                            if truth["truth"] == "same":
                                withheld = np.column_stack(
                                    (_encode_p(h[held, arm], z, sw), col1_h, np.full(len(held), -1, np.int8))
                                )
                                for ar in allele_metrics(
                                    withheld,
                                    layout,
                                    freq[held],
                                    tv[held],
                                    z,
                                    t_chk,
                                    g[held, arm] == 1,
                                    sp_all["bin_col0"],
                                    fh_all["bin_col0"],
                                    s39_rec,
                                    family=True,
                                ):
                                    trans_rows.append(dict(**key, **ar))

            # 2b. Real Mendelian crossover-centered windows on chr20
            p_anc, q_anc, a_anc, b_anc = g[anc_all][:, [arm, 1 - arm, 2, 3]].T
            ta, _ = transmitted(a_anc, q_anc)
            tb, _ = transmitted(b_anc, q_anc)
            ok = (p_anc == 1) & (ta >= 0) & (tb >= 0)
            xos = _find_mendelian_crossovers(cm[anc_all[ok]], ta[ok] == tb[ok])
            for xi, xo in enumerate(xos):
                for length in LENGTHS:
                    rng_xo = np.random.default_rng([SEED, 704, unit, arm, xi, length])
                    jitter = float(rng_xo.uniform(-0.75, 0.75)) if length == 5 else float(rng_xo.uniform(-1.5, 1.5))
                    w_lo = xo["mid_cm"] - length / 2.0 + jitter
                    w_hi = w_lo + length
                    if w_lo < float(cm[0]) or w_hi > float(cm[-1]):
                        continue
                    ix = det_all[(cm[det_all] >= w_lo) & (cm[det_all] < w_hi)]
                    if len(ix) < 40:
                        continue
                    x = (cm[ix] - w_lo) / float(length)
                    b_rel_cm = xo["mid_cm"] - w_lo
                    # Test natural phase, separated switch (+/- 1.5 cM), near switch (+/- 0.5 cM), coincident switch (0 cM)
                    sw_tests = [("natural", None, "genuine_boundary")]
                    for tag, delta in (("switch_far", 1.5), ("switch_near", 0.5), ("switch_coinc", 0.0)):
                        # Put switch on the shared side when delta > 0
                        s_cm = (b_rel_cm - delta) if xo["side"] == "left" else (b_rel_cm + delta)
                        if 0.5 <= s_cm <= length - 0.5:
                            sw_tests.append((tag, s_cm / float(length), "combined"))
                    for layout in ("PDS", "PSS", "PPS"):
                        if layout == "PDS":
                            col1 = g[ix, 2]
                        elif layout == "PSS":
                            col1 = masked[ix, 0]
                        else:
                            col1 = _encode_p(h[ix, 2], x, None)
                        for cond, sw_frac, truth_ev in sw_tests:
                            y = np.column_stack((_encode_p(h[ix, arm], x, sw_frac), col1, masked[ix, 1]))
                            rec, _, _, _ = _score_emp_window(
                                layout, y, freq[ix], tv[ix], x, length, params[layout]
                            )
                            xo_rows.append(
                                dict(
                                    source="1000G_nuclear_xo",
                                    family=groups[parents],
                                    unit=unit,
                                    reference=area,
                                    chrom=20,
                                    boundary_kind="opposite_crossover",
                                    parent=("father", "mother")[arm],
                                    xo_idx=xi,
                                    xo_lo_cm=round(xo["lo_cm"], 4),
                                    xo_hi_cm=round(xo["hi_cm"], 4),
                                    xo_purity=xo["purity"],
                                    length=length,
                                    w_lo_cm=round(w_lo, 4),
                                    truth_side=xo["side"],
                                    b_cm=round(b_rel_cm, 4),
                                    s_cm=_fmt(sw_frac * length if sw_frac is not None else float("nan")),
                                    condition=cond,
                                    truth_class=truth_ev,
                                    layout=layout,
                                    **rec,
                                )
                            )

    # --- 3. Extended 3-generation lineages: (grandparent [P], aunt/uncle [D], grandchild [S]) ---
    # Establish grandparental origin and same-copy status strictly via unphased Mendelian subtraction!
    for tg_idx, tg in enumerate(panel.three_gen, 1):
        gpf, gpm = tg["gp_father"], tg["gp_mother"]
        if gpf == "0" or gpm == "0" or not tg["aunts"]:
            continue
        gc, mid, spouse = tg["grandchild"], tg["mid_parent"], tg["other_parent"]
        aunt = tg["aunts"][0]
        persons = [gpf, gpm, aunt, mid, spouse, gc]
        areas = {panel.pops[x][1] for x in persons if x in panel.pops}
        area = areas.pop() if len(areas) == 1 else "pool"
        freq = refs[area]
        h = panel.h[:, [panel.idx[x] for x in persons]]
        g = h.sum(axis=2, dtype=np.int8)
        rng_tg = np.random.default_rng([SEED, 720, tg_idx])
        gc_s = one(g[:, 5:6], rng_tg, 0.8)[:, 0]
        fam_meta.append(
            dict(
                kind="three_gen",
                family=f"3GEN_{tg_idx}",
                unit=tg_idx,
                reference=area,
                focal=f"{gpf}/{gpm}",
                partners=f"aunt={aunt},mid={mid},gc={gc}",
            )
        )

        # Grandchild's allele transmitted from mid_parent (unphased subtraction against spouse)
        t_gc_all, _ = transmitted(g[anc_all, 5], g[anc_all, 4])
        # Sites where gpf and gpm are opposite homozygotes establish which grandparent supplied mid_parent's transmitted copy!
        for gp_slot, gp_name in ((0, "gp_father"), (1, "gp_mother")):
            other_gp = 1 - gp_slot
            g_gp = g[anc_all, gp_slot]
            g_ogp = g[anc_all, other_gp]
            g_aunt = g[anc_all, 2]
            opp_hom = ((g_gp == 0) & (g_ogp == 2)) | ((g_gp == 2) & (g_ogp == 0))
            ok_orig = opp_hom & (t_gc_all >= 0)
            from_gp = t_gc_all[ok_orig] == (g_gp[ok_orig] // 2)

            # Also check aunt vs gc copy agreement when from_gp is true (gp het, other_gp hom)
            t_aunt_all, _ = transmitted(g_aunt, g_ogp)
            ok_same = (g_gp == 1) & (t_aunt_all >= 0) & (t_gc_all >= 0)

            # 3a. Detect REAL grandparent-origin crossovers (drop_last boundaries!)
            xos_orig = _find_mendelian_crossovers(cm[anc_all[ok_orig]], from_gp, min_flank_cm=2.5, min_sites_flank=10)
            for xi, xo in enumerate(xos_orig):
                # Verify whether on the from_gp=True flank, aunt and gc share the SAME copy of gp!
                flank_lo = xo["mid_cm"] - 4.0 if xo["side"] == "left" else xo["mid_cm"]
                flank_hi = xo["mid_cm"] if xo["side"] == "left" else xo["mid_cm"] + 4.0
                in_flank = ok_same & (cm[anc_all] >= flank_lo) & (cm[anc_all] <= flank_hi)
                if int(in_flank.sum()) < 8:
                    continue
                same_frac = float((t_aunt_all[in_flank] == t_gc_all[in_flank]).mean())
                if same_frac < 0.90:
                    continue  # Opposite copy on the shared flank -> not common sharing!
                for length in LENGTHS:
                    rng_xo = np.random.default_rng([SEED, 725, tg_idx, gp_slot, xi, length])
                    jitter = float(rng_xo.uniform(-0.75, 0.75)) if length == 5 else float(rng_xo.uniform(-1.5, 1.5))
                    w_lo = xo["mid_cm"] - length / 2.0 + jitter
                    w_hi = w_lo + length
                    if w_lo < float(cm[0]) or w_hi > float(cm[-1]):
                        continue
                    ix = det_all[(cm[det_all] >= w_lo) & (cm[det_all] < w_hi)]
                    if len(ix) < 40:
                        continue
                    x = (cm[ix] - w_lo) / float(length)
                    b_rel_cm = xo["mid_cm"] - w_lo
                    # Test natural (genuine_boundary drop_last!), far/near switch, AND coincident switch (Theorem 3!)
                    sw_tests = [("natural", None, "genuine_boundary")]
                    for tag, delta in (("switch_far", 1.5), ("switch_near", 0.5), ("switch_coinc", 0.0)):
                        s_cm = (b_rel_cm - delta) if xo["side"] == "left" else (b_rel_cm + delta)
                        if 0.5 <= s_cm <= length - 0.5:
                            sw_tests.append((tag, s_cm / float(length), "combined"))
                    for layout in ("PDS", "PPS"):
                        col1 = g[ix, 2] if layout == "PDS" else _encode_p(h[ix, 2], x, None)
                        for cond, sw_frac, truth_ev in sw_tests:
                            y = np.column_stack((_encode_p(h[ix, gp_slot], x, sw_frac), col1, gc_s[ix]))
                            rec, _, _, _ = _score_emp_window(
                                layout, y, freq[ix], tv[ix], x, length, params[layout]
                            )
                            xo_rows.append(
                                dict(
                                    source="1000G_3gen_xo",
                                    family=f"3GEN_{tg_idx}",
                                    unit=tg_idx,
                                    reference=area,
                                    chrom=20,
                                    boundary_kind="drop_last_3gen",
                                    parent=gp_name,
                                    xo_idx=xi,
                                    xo_lo_cm=round(xo["lo_cm"], 4),
                                    xo_hi_cm=round(xo["hi_cm"], 4),
                                    xo_purity=xo["purity"],
                                    length=length,
                                    w_lo_cm=round(w_lo, 4),
                                    truth_side=xo["side"],
                                    b_cm=round(b_rel_cm, 4),
                                    s_cm=_fmt(sw_frac * length if sw_frac is not None else float("nan")),
                                    condition=cond,
                                    truth_class=truth_ev,
                                    layout=layout,
                                    **rec,
                                )
                            )

            # 3b. Nonoverlapping 5 and 10 cM windows in 3-gen families
            for length in LENGTHS:
                for start, ix, _, anc, _ in panel.win[length]:
                    t_gc_w, _ = transmitted(g[anc, 5], g[anc, 4])
                    g_gp_w, g_ogp_w, g_aunt_w = g[anc, gp_slot], g[anc, other_gp], g[anc, 2]
                    opp_w = (((g_gp_w == 0) & (g_ogp_w == 2)) | ((g_gp_w == 2) & (g_ogp_w == 0))) & (t_gc_w >= 0)
                    if int(opp_w.sum()) < 10:
                        continue
                    orig_rate = float((t_gc_w[opp_w] == (g_gp_w[opp_w] // 2)).mean())
                    if orig_rate <= 0.05:
                        truth_lbl = "drop_gc"
                    elif orig_rate >= 0.95:
                        t_au_w, _ = transmitted(g_aunt_w, g_ogp_w)
                        ok_s = (g_gp_w == 1) & (t_au_w >= 0) & (t_gc_w >= 0)
                        if int(ok_s.sum()) < 10:
                            continue
                        same_r = float((t_au_w[ok_s] == t_gc_w[ok_s]).mean())
                        truth_lbl = "same" if same_r >= 0.95 else ("opposite" if same_r <= 0.05 else "ambiguous")
                    else:
                        truth_lbl = "ambiguous"
                    if truth_lbl == "ambiguous":
                        continue
                    x = (cm[ix] - start) / float(length)
                    sw_cut = float(np.random.default_rng([SEED, 728, tg_idx, gp_slot, start, length]).uniform(0.30, 0.70))
                    for cond, sw in (("ordinary", None), ("exchange", sw_cut)):
                        y = np.column_stack((_encode_p(h[ix, gp_slot], x, sw), g[ix, 2], gc_s[ix]))
                        rec, _, _, _ = _score_emp_window("PDS", y, freq[ix], tv[ix], x, length, params["PDS"])
                        grid_rows.append(
                            dict(
                                source="1000G_3gen",
                                family=f"3GEN_{tg_idx}",
                                unit=tg_idx,
                                reference=area,
                                chrom=20,
                                length=length,
                                start=start,
                                parent=gp_name,
                                layout="PDS",
                                condition=cond,
                                truth=truth_lbl,
                                left=int(opp_w.sum()),
                                right=0,
                                agree=int(round(orig_rate * int(opp_w.sum()))),
                                label_errors=0,
                                check_errors=0,
                                switch_cm=_fmt(sw * length if sw is not None else float("nan")),
                                **rec,
                            )
                        )

    # --- 4. Half-sibling family (NA19238 -> NA19240 and NA18913; NA18913 father unsampled) ---
    for hs_idx, hs in enumerate(panel.half_sibs, 1):
        sp_id, ca, oa, cb, ob = hs["shared_parent"], hs["child_a"], hs["other_a"], hs["child_b"], hs["other_b"]
        # Ensure ca has known other parent oa; cb may have unsampled other parent (use homozygote subtraction)
        if oa == "0" and ob != "0":
            ca, oa, cb, ob = cb, ob, ca, oa
        if oa == "0":
            continue
        persons = [sp_id, oa, ca, cb]
        areas = {panel.pops[x][1] for x in persons if x in panel.pops}
        area = areas.pop() if len(areas) == 1 else "pool"
        freq = refs[area]
        h = panel.h[:, [panel.idx[x] for x in persons]]
        g = h.sum(axis=2, dtype=np.int8)
        rng_hs = np.random.default_rng([SEED, 740, hs_idx])
        cb_s = one(g[:, 3:4], rng_hs, 0.8)[:, 0]
        fam_meta.append(
            dict(
                kind="half_sib",
                family=f"HS_{hs_idx}",
                unit=hs_idx,
                reference=area,
                focal=sp_id,
                partners=f"{ca},{cb}",
            )
        )
        for length in LENGTHS:
            for start, ix, _, anc, _ in panel.win[length]:
                ta_w, _ = transmitted(g[anc, 2], g[anc, 1])
                # Unambiguous allele in cb whenever cb is homozygous (0 -> 0, 2 -> 1)
                tb_w = np.where((g[anc, 3] == 0) | (g[anc, 3] == 2), g[anc, 3] // 2, -1)
                ok = (g[anc, 0] == 1) & (ta_w >= 0) & (tb_w >= 0)
                early = cm[anc] < start + length / 2.0
                nl, nr = int((ok & early).sum()), int((ok & ~early).sum())
                n_ok = nl + nr
                agree = int((ok & (ta_w == tb_w)).sum())
                truth_lbl = "ambiguous"
                if min(nl, nr) >= 2 and n_ok >= 12:
                    if agree / n_ok >= 0.95:
                        truth_lbl = "same"
                    elif agree / n_ok <= 0.05:
                        truth_lbl = "opposite"
                x = (cm[ix] - start) / float(length)
                sw_cut = float(np.random.default_rng([SEED, 742, hs_idx, start, length]).uniform(0.30, 0.70))
                for cond, sw in (("ordinary", None), ("exchange", sw_cut)):
                    y = np.column_stack((_encode_p(h[ix, 0], x, sw), g[ix, 2], cb_s[ix]))
                    rec, _, _, _ = _score_emp_window("PDS", y, freq[ix], tv[ix], x, length, params["PDS"])
                    grid_rows.append(
                        dict(
                            source="1000G_halfsib",
                            family=f"HS_{hs_idx}",
                            unit=hs_idx,
                            reference=area,
                            chrom=20,
                            length=length,
                            start=start,
                            parent="shared_parent",
                            layout="PDS",
                            condition=cond,
                            truth=truth_lbl,
                            left=nl,
                            right=nr,
                            agree=agree,
                            label_errors=0,
                            check_errors=0,
                            switch_cm=_fmt(sw * length if sw is not None else float("nan")),
                            **rec,
                        )
                    )

    return grid_rows, xo_rows, ctrl_rows, trans_rows, fam_meta


def run_vasterhus(a, params):
    """Independent medieval Västerhus family (chr14 & chr22, pedigree-free GLIMPSE2 phasing)."""
    import h5py

    if a.vasterhus_h5 is None or a.vasterhus_panel is None:
        return [], [], []
    grid_rows, xo_rows, trans_rows = [], [], []
    # Columns in ancient{c}.npz are father(mbv190), mother(mbv111), daughter(wes056), son(mbv250)
    # In anc5_ch{c}.h5 samples are ['VK20', 'wes056', 'mbv111', 'mbv190', 'mbv250']
    H5_COL = {"father": 3, "mother": 2, "daughter": 1, "son": 4}

    for chrom in (14, 22):
        with np.load(a.vasterhus_panel / f"ancient{chrom}.npz") as z:
            pos = z["pos"]
            cm = z["cm"]
            tv = z["tv"]
            freq = z["freq"]
            g = z["g"]  # (M, 4): father, mother, daughter, son (-1 if GP < 0.99)
            obs_daughter = z["observed"]  # direct observed AADR single-allele calls!

        with h5py.File(a.vasterhus_h5 / f"anc5_ch{chrom}.h5") as hf:
            h5_pos = hf["variants/POS"][:]
            h5_gt = hf["calldata/GT"][:]
            h5_gp = hf["calldata/GP"][:]
        pos_map = {int(p): i for i, p in enumerate(h5_pos)}
        ix_h5 = np.array([pos_map[int(p)] for p in pos], dtype=int)
        gt_f = h5_gt[ix_h5, H5_COL["father"], :]
        gp_f = h5_gp[ix_h5, H5_COL["father"], :].max(axis=1)
        gt_m = h5_gt[ix_h5, H5_COL["mother"], :]
        gp_m = h5_gp[ix_h5, H5_COL["mother"], :].max(axis=1)
        phased_parents = [(gt_f, gp_f, "father", 0), (gt_m, gp_m, "mother", 1)]

        bucket = hashed(pos) % 5
        anc_all = np.flatnonzero(bucket < 2)
        held_all = np.flatnonzero(bucket == 2)
        det_all = thin_indices(pos, cm, tv, 0.01)

        for h_p, gp_p, pname, arm in phased_parents:
            # Unphased Mendelian windows (using high-confidence GP>=0.99 unphased g)
            for length in LENGTHS:
                for start in range(int(math.ceil(cm.min() / length)) * length, int(cm.max()) - length + 1, length):
                    in_w = (cm >= start) & (cm < start + length)
                    ix = det_all[in_w[det_all]]
                    anc = anc_all[in_w[anc_all]]
                    held = held_all[in_w[held_all]]
                    if len(ix) < 20:
                        continue
                    truth = label(g[anc][:, [arm, 1 - arm, 2, 3]], cm[anc] < start + length / 2.0)
                    t_chk, err_chk = transmitted(g[held, 3], g[held, 1 - arm])
                    x = (cm[ix] - start) / float(length)
                    z = (cm[held] - start) / float(length)
                    sw_cut = float(np.random.default_rng([SEED, 810, chrom, arm, start, length]).uniform(0.30, 0.70))
                    # Parent in P (masked where GP < 0.99), son in D (unphased g[:, 3]), daughter in S (direct ancient obs!)
                    p_valid_ix = gp_p[ix] >= 0.99
                    p_valid_h = gp_p[held] >= 0.99
                    for cond, sw in (("natural_glimpse", None), ("exchange", sw_cut)):
                        p_col = np.where(p_valid_ix, _encode_p(h_p[ix], x, sw), -1)
                        y = np.column_stack((p_col, g[ix, 3], obs_daughter[ix]))
                        rec, sp_all, fh_all, s39_rec = _score_emp_window(
                            "PDS", y, freq[ix], tv[ix], x, length, params["PDS"]
                        )
                        key = dict(
                            source="Vasterhus_ancient",
                            family="Vasterhus",
                            unit=900 + chrom,
                            reference="AF_ALL",
                            chrom=chrom,
                            length=length,
                            start=start,
                            parent=pname,
                            layout="PDS",
                            condition=cond,
                        )
                        grid_rows.append(
                            dict(
                                **key,
                                **truth,
                                check_errors=int(err_chk.sum()),
                                switch_cm=_fmt(sw * length if sw is not None else float("nan")),
                                **rec,
                            )
                        )
                        if truth["truth"] == "same":
                            p_col_h = np.where(p_valid_h, _encode_p(h_p[held], z, sw), -1)
                            # Daughter (obs_daughter) predicts son's transmission (t_chk) when son & other parent hidden!
                            withheld = np.column_stack(
                                (p_col_h, obs_daughter[held], np.full(len(held), -1, np.int8))
                            )
                            for ar in allele_metrics(
                                withheld,
                                "PSS",
                                freq[held],
                                tv[held],
                                z,
                                t_chk,
                                g[held, arm] == 1,
                                sp_all["bin_col0"],
                                fh_all["bin_col0"],
                                s39_rec,
                                family=True,
                            ):
                                trans_rows.append(dict(**key, **ar))

            # Real Västerhus sibling crossovers
            p_anc, q_anc, a_anc, b_anc = g[anc_all][:, [arm, 1 - arm, 2, 3]].T
            ta, _ = transmitted(a_anc, q_anc)
            tb, _ = transmitted(b_anc, q_anc)
            ok = (p_anc == 1) & (ta >= 0) & (tb >= 0)
            xos = _find_mendelian_crossovers(cm[anc_all[ok]], ta[ok] == tb[ok], min_flank_cm=2.5, min_sites_flank=8)
            for xi, xo in enumerate(xos):
                for length in LENGTHS:
                    w_lo = xo["mid_cm"] - length / 2.0
                    w_hi = w_lo + length
                    if w_lo < float(cm[0]) or w_hi > float(cm[-1]):
                        continue
                    ix = det_all[(cm[det_all] >= w_lo) & (cm[det_all] < w_hi)]
                    if len(ix) < 35:
                        continue
                    x = (cm[ix] - w_lo) / float(length)
                    b_rel_cm = xo["mid_cm"] - w_lo
                    p_valid_ix = gp_p[ix] >= 0.99
                    for cond, sw_frac, truth_ev in (
                        ("natural_glimpse", None, "genuine_boundary"),
                        ("switch_far", ((b_rel_cm - 1.5) if xo["side"] == "left" else (b_rel_cm + 1.5)) / length, "combined"),
                    ):
                        if sw_frac is not None and not (0.1 <= sw_frac <= 0.9):
                            continue
                        p_col = np.where(p_valid_ix, _encode_p(h_p[ix], x, sw_frac), -1)
                        y = np.column_stack((p_col, g[ix, 3], obs_daughter[ix]))
                        rec, _, _, _ = _score_emp_window("PDS", y, freq[ix], tv[ix], x, length, params["PDS"])
                        xo_rows.append(
                            dict(
                                source="Vasterhus_xo",
                                family="Vasterhus",
                                unit=900 + chrom,
                                reference="AF_ALL",
                                chrom=chrom,
                                boundary_kind="ancient_opposite_xo",
                                parent=pname,
                                xo_idx=xi,
                                xo_lo_cm=round(xo["lo_cm"], 4),
                                xo_hi_cm=round(xo["hi_cm"], 4),
                                xo_purity=xo["purity"],
                                length=length,
                                w_lo_cm=round(w_lo, 4),
                                truth_side=xo["side"],
                                b_cm=round(b_rel_cm, 4),
                                s_cm=_fmt(sw_frac * length if sw_frac is not None else float("nan")),
                                condition=cond,
                                truth_class=truth_ev,
                                layout="PDS",
                                **rec,
                            )
                        )
    return grid_rows, xo_rows, trans_rows


def run_ancibd_comparison(a, panel, xo_rows):
    """External segment caller comparison using ancIBD on 1000G chr20 family pairs."""
    if a.haproh_ref is None:
        return []
    import h5py
    from ancIBD.run import hapBLOCK_chrom

    # Collect unique family members participating in nuclear siblings and 3-gen lineages
    pairs_to_test = []
    seen = set()
    # 1. Sibling pairs (share IBD1 / IBD2 segments interrupted by crossovers)
    for parents, kids in panel.families.items():
        if len(kids) == 2:
            p_key = ("sib", kids[0], kids[1])
            if p_key not in seen:
                seen.add(p_key)
                pairs_to_test.append((p_key[0], kids[0], kids[1], parents[0]))
    # 2. Aunt/uncle - grandchild pairs (share IBD1 segments ending at real drop-out crossovers!)
    for tg in panel.three_gen:
        if tg["gp_father"] != "0" and tg["gp_mother"] != "0" and tg["aunts"]:
            aunt, gc = tg["aunts"][0], tg["grandchild"]
            for gp in (tg["gp_father"], tg["gp_mother"]):
                p_key = ("gp_gc", gp, gc)
                if p_key not in seen:
                    seen.add(p_key)
                    pairs_to_test.append(("gp_gc", gp, gc, aunt))
            p_key = ("avuncular", aunt, gc)
            if p_key not in seen:
                seen.add(p_key)
                pairs_to_test.append(("avuncular", aunt, gc, tg["gp_father"]))

    people = sorted({x for _, a_id, b_id, _ in pairs_to_test for x in (a_id, b_id)})
    # Map chr20 GRCh38 genetic positions to the 1240k Phase 3 chr20 HDF5 SNP density (~30k sites)
    # Using panel's own chr20 sites thinned to 1240k-like density (~0.0035 cM -> ~30,000 SNPs, exact GRCh38 cM!)
    # AND create phase-switched synthetic copies (switching phase every 25 cM at 25, 50, 75 cM)
    cm = panel.meta["cm"]
    pos = panel.meta["pos"]
    # Uniformly thin to ~1240k density (~30,000 SNPs on chr20, ~280 SNPs/cM)
    keep_1240 = thin_indices(pos, cm, panel.meta["tv"], 0.003)
    cm_s = cm[keep_1240]
    pos_s = pos[keep_1240]
    af_s = panel.pooled[keep_1240]

    # Build temporary ancIBD HDF5 containing natural AND controlled-switch copies
    tmp_dir = a.out / "ancibd_tmp"
    tmp_dir.mkdir(exist_ok=True, parents=True)
    h5_path = tmp_dir / "ch20.h5"

    sample_ids = []
    gt_list = []
    gp_list = []
    # Controlled phase-switch positions at 25.0, 50.0, 75.0 cM
    sw_mask = ((cm_s >= 25.0) & (cm_s < 50.0)) | (cm_s >= 75.0)

    for pid in people:
        col = panel.idx[pid]
        h_nat = panel.h[keep_1240, col, :].astype(np.int8)  # (M, 2)
        h_sw = h_nat.copy()
        h_sw[sw_mask] = h_nat[sw_mask][:, ::-1]
        for suffix, hm in (("", h_nat), ("_SW", h_sw)):
            sample_ids.append(pid + suffix)
            gt_list.append(hm)
            dos = hm.sum(axis=1)
            gp = np.full((len(dos), 3), 0.0005, dtype=np.float32)
            gp[np.arange(len(dos)), dos] = 0.999
            gp_list.append(gp)

    gt_arr = np.stack(gt_list, axis=1)  # (M, N, 2)
    gp_arr = np.stack(gp_list, axis=1)  # (M, N, 3)

    with h5py.File(h5_path, "w") as hf:
        dt = h5py.string_dtype(encoding="utf-8")
        hf.create_dataset("samples", data=np.array(sample_ids, dtype=object), dtype=dt)
        vg = hf.create_group("variants")
        vg.create_dataset("POS", data=pos_s.astype(np.int64))
        vg.create_dataset("MAP", data=(cm_s / 100.0).astype(np.float64))
        vg.create_dataset("AF_ALL", data=af_s.astype(np.float32))
        cg = hf.create_group("calldata")
        cg.create_dataset("GT", data=gt_arr)
        cg.create_dataset("GP", data=gp_arr)

    anc_rows = []
    for rel, id1, id2, _ in pairs_to_test:
        for cond, s1, s2 in (("natural", id1, id2), ("switched_p1", id1 + "_SW", id2)):
            df_ibd, _, _ = hapBLOCK_chrom(
                folder_in=str(tmp_dir / "ch"),
                iids=[s1, s2],
                ch=20,
                output=False,
                p_col="variants/AF_ALL",
                min_cm=4.0,
            )
            if len(df_ibd) == 0:
                anc_rows.append(
                    dict(
                        rel=rel,
                        id1=id1,
                        id2=id2,
                        condition=cond,
                        n_segs=0,
                        seg_idx=0,
                        start_cm="NA",
                        end_cm="NA",
                        length_cm=0.0,
                    )
                )
            else:
                for si, srow in df_ibd.reset_index(drop=True).iterrows():
                    anc_rows.append(
                        dict(
                            rel=rel,
                            id1=id1,
                            id2=id2,
                            condition=cond,
                            n_segs=len(df_ibd),
                            seg_idx=int(si) + 1,
                            start_cm=round(float(srow["StartM"]) * 100.0, 4),
                            end_cm=round(float(srow["EndM"]) * 100.0, 4),
                            length_cm=round(float(srow["lengthM"]) * 100.0, 4),
                        )
                    )
    # Clean up temporary HDF5 after saving compact TSV results
    h5_path.unlink(missing_ok=True)
    try:
        tmp_dir.rmdir()
    except OSError:
        pass
    return anc_rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", type=Path)
    ap.add_argument("panel", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--vasterhus-panel", type=Path, default=None)
    ap.add_argument("--vasterhus-h5", type=Path, default=None)
    ap.add_argument("--haproh-ref", type=Path, default=None)
    a = ap.parse_args()

    require((a.out / "calibration_params.tsv").is_file(), "calibration_params.tsv required first")
    params = {r["layout"]: r for r in read(a.out / "calibration_params.tsv")}
    panel = Panel(a.inputs, a.panel)

    grid_rows, xo_rows, ctrl_rows, trans_rows, fam_meta = run_1000g_families(a, panel, params)
    v_grid, v_xo, v_trans = run_vasterhus(a, params)
    grid_rows.extend(v_grid)
    xo_rows.extend(v_xo)
    trans_rows.extend(v_trans)

    anc_rows = run_ancibd_comparison(a, panel, xo_rows)

    for name, rows in (
        ("families", fam_meta),
        ("emp_grid", grid_rows),
        ("emp_crossovers", xo_rows),
        ("emp_controls", ctrl_rows),
        ("emp_transmissions", trans_rows),
        ("emp_ancibd", anc_rows),
    ):
        if rows:
            save(a.out / f"{name}.tsv", rows)
        print(f"{name}: {len(rows)} rows", flush=True)


if __name__ == "__main__":
    main()
