"""Simulation, calibration, separation sweep, stress grid, and timing benchmarks.

All parameters (LD temperature tau, DP penalties, FHMM transition rates,
unresolved thresholds, and whole-interval discovery cutoffs) are fit strictly
on TRAIN (JPT, TSI) and frozen before evaluating held-out TEST (CDX, FIN, STU, ACB).
"""
import argparse
from hashlib import sha256
import importlib.util
from itertools import product
import math
from multiprocessing import get_context
from pathlib import Path
import time

import numpy as np

from panel import (
    BIN_CM,
    LAYOUTS,
    LENGTHS,
    PRIMARY_LAYOUTS,
    SEED,
    TEST,
    TRAIN,
    Panel,
    read,
    require,
    save,
)
from model import (
    HYPOTHESES,
    allele_metrics,
    classify_event,
    factored_model,
)

ROOT = Path(__file__).resolve().parent


def _load_s39():
    spec = importlib.util.spec_from_file_location(
        "study39_model", ROOT.parent / "39_phased_copy" / "model.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


S39 = _load_s39()
FULL_CLASSES = ("continuous", "phase_error")
TAU_GRID = (0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50, 0.60, 0.75, 1.0)
PEN_GRID = (2.5, 3.0, 3.5, 4.0, 4.5, 5.0)
RHO_GRID = (0.01, 0.02, 0.04, 0.08)

STRESS_SPECS = (
    ("ordinary", 0.80, 0.01, "local", "0.01"),
    ("cov55", 0.55, 0.01, "local", "0.01"),
    ("cov30", 0.30, 0.01, "local", "0.01"),
    ("err02", 0.80, 0.02, "local", "0.01"),
    ("err05", 0.80, 0.05, "local", "0.01"),
    ("ref_shifted", 0.80, 0.01, "shifted", "0.01"),
    ("ref_distant", 0.80, 0.01, "distant", "0.01"),
    ("dens05", 0.80, 0.01, "local", "0.05"),
    ("dens10", 0.80, 0.01, "local", "0.10"),
    ("s39_combined", 0.55, 0.02, "shifted", "0.01"),
    ("severe", 0.55, 0.02, "shifted", "0.05"),
)


def scenario_defs(n):
    """Return ordered list of (case_name, truth_class, pattern_pair, has_switch, boundary_kind)."""
    common = ["AB", "AC", "AD", "AE"][:n]
    extra = common.copy()
    extra[-1] = extra[-2]
    bg = ["AB", "CD", "EF", "GH"][:n]

    drop_last = common.copy()
    drop_last[-1] = bg[-1]
    drop_p = common.copy()
    drop_p[0] = bg[-1]

    # Opposite-copy boundary: partner n-1 crosses to B (or partner 1 crosses to B on odd reps)
    opp_last = common.copy()
    opp_last[-1] = "B" + opp_last[-1][1]
    opp_first = common.copy()
    opp_first[1] = "B" + opp_first[1][1]

    first = ["AB", "AC", "DE", "DF"][:n]
    second = ["AB", "DE", "AC", "DF"][:n]
    cycle = ["AB", "AC", "BC", "AD"][:n]

    specs = [
        # 1. continuous
        ("common", "continuous", [common], False, "none"),
        ("extra", "continuous", [extra], False, "none"),
        # 2. phase_error
        ("common_sw", "phase_error", [common], True, "none"),
        ("extra_sw", "phase_error", [extra], True, "none"),
        # 3. genuine_boundary
        ("partial_drop", "genuine_boundary", [common, drop_last], False, "drop_last"),
        ("partial_opposite", "genuine_boundary", [common, opp_last, opp_first], False, "opposite"),
        ("partial_drop_p", "genuine_boundary", [common, drop_p], False, "drop_p"),
        ("partial_bg", "genuine_boundary", [common, bg], False, "bg"),
        # 4. combined
        ("comb_drop", "combined", [common, drop_last], True, "drop_last"),
        ("comb_opposite", "combined", [common, opp_last, opp_first], True, "opposite"),
        ("comb_drop_p", "combined", [common, drop_p], True, "drop_p"),
        ("comb_bg", "combined", [common, bg], True, "bg"),
        # 5. background_subgroup (static, changing, and phase-switched variants)
        ("background", "background_subgroup", [bg], False, "none"),
        ("background_sw", "background_subgroup", [bg], True, "none"),
        ("cycle", "background_subgroup", [cycle], False, "none"),
        ("cycle_sw", "background_subgroup", [cycle], True, "none"),
        ("partner", "background_subgroup", [first, second], False, "partner"),
        ("partner_sw", "background_subgroup", [first, second], True, "partner"),
    ]
    for i in range(n):
        sub = common.copy()
        sub[i] = bg[-1]
        specs.append((f"drop{i}", "background_subgroup", [sub], False, "none"))
        bridge = ["AC", "BD", "BE"][: n - 1]
        bridge.insert(i, "AB")
        specs.append((f"bridge{i}", "background_subgroup", [bridge], False, "none"))
    # Phase-switched subgroup and bridge controls
    specs.append(("drop_last_sw", "background_subgroup", [drop_last], True, "none"))
    br0 = ["AB"] + ["AC", "BD", "BE"][: n - 1]
    specs.append(("bridge0_sw", "background_subgroup", [br0], True, "none"))
    return specs


def _encode_obs(h, layout, rand, missing, errors, flip0, flip1, avail=0.80, err_rate=0.01):
    a = h ^ (errors < err_rate).astype(np.int8)
    y = np.empty(h.shape[:2], dtype=np.int8)
    phased_seen = 0
    for j, kind in enumerate(layout):
        if kind == "P":
            fl = flip0 if phased_seen == 0 else flip1
            phased_seen += 1
            y[:, j] = np.where(fl, 2 * a[:, j, 1] + a[:, j, 0], 2 * a[:, j, 0] + a[:, j, 1])
        elif kind == "D":
            y[:, j] = a[:, j, 0] + a[:, j, 1]
        else:
            y[:, j] = np.where(
                missing[:, j] > avail, -1, np.where(rand[:, j] < 0.5, a[:, j, 0], a[:, j, 1])
            )
    return y


def _s39_compare(layout, y, f, tv, x):
    """Run unchanged Study 39 model (collapsing 2nd phased column to D for PPS)."""
    if layout == "PPS":
        yc = y.copy()
        yc[:, 1] = np.where(y[:, 1] >= 0, (y[:, 1] // 2) + (y[:, 1] % 2), -1)
        return S39.model("PDS").compare(yc, f, tv, x)
    return S39.model(layout).compare(y, f, tv, x)


def _iou(pred_mask, true_mask):
    inter = int(np.sum(pred_mask & true_mask))
    union = int(np.sum(pred_mask | true_mask))
    return 1.0 if union == 0 else inter / union


def _s39_mask(rec, B):
    if rec["pooled"] > 0:
        return np.ones(B, dtype=bool)
    if rec["alt"] == "left":
        cut = int(round(rec["altcut"] * B / 8.0))
        m = np.zeros(B, dtype=bool)
        m[:cut] = True
        return m
    if rec["alt"] == "right":
        cut = int(round(rec["altcut"] * B / 8.0))
        m = np.zeros(B, dtype=bool)
        m[cut:] = True
        return m
    return np.zeros(B, dtype=bool)


def _true_bin_mask(truth_class, side, b_frac, B):
    if truth_class in FULL_CLASSES:
        return np.ones(B, dtype=bool)
    if truth_class in ("genuine_boundary", "combined"):
        centers = (np.arange(B, dtype=np.float64) + 0.5) / B
        return (centers < b_frac) if side == "left" else (centers >= b_frac)
    return np.zeros(B, dtype=bool)


def _is_identifiable(truth_class, b_kind, side, b_frac, s_frac, tol=1e-9):
    """Exact algebraic identifiability flag for combined events."""
    if truth_class != "combined":
        return 1
    if b_kind in ("drop_p", "bg"):
        # Identifiable iff phase switch falls strictly inside the shared common side
        return int((s_frac < b_frac - tol) if side == "left" else (s_frac > b_frac + tol))
    if b_kind == "opposite":
        # Coincident s == b on opposite-copy crossover is algebraically identical to partner crossover
        return int(abs(s_frac - b_frac) > 1e-6)
    return 1


def draw_trial(
    panel,
    pop,
    length,
    layout,
    spec,
    rep,
    *,
    avail=0.80,
    err_rate=0.01,
    ref_mode="local",
    density="0.01",
    fixed_delta_cm=None,
    multi_mode=None,
    seed_offset=0,
):
    """Construct linked chromosome 20 haplotypes and observations for one trial."""
    case_name, truth_class, pat_list, has_switch, b_kind = spec
    n = len(layout)
    B = int(round(length / BIN_CM))
    all_pops = TRAIN + TEST
    case_seed = int.from_bytes(sha256(case_name.encode("utf8")).digest()[:4], "big")
    rng = np.random.default_rng(
        [
            SEED + seed_offset,
            all_pops.index(pop),
            length,
            LAYOUTS.index(layout),
            case_seed,
            rep,
        ]
    )
    window = panel.win[length]
    start, sites01, _, _, held = window[rng.integers(len(window))]
    if density == "0.01":
        sites = sites01
    else:
        pool_thin = panel.thin05 if density == "0.05" else panel.thin10
        cm_all = panel.meta["cm"]
        mask = (cm_all[pool_thin] >= start) & (cm_all[pool_thin] < start + length)
        sites = pool_thin[mask]

    need_held = truth_class in ("continuous", "phase_error", "genuine_boundary", "combined")
    idx = np.r_[sites, held] if need_held else sites
    count = len(sites)
    x = (panel.meta["cm"][idx] - start) / float(length)
    tv = panel.meta["tv"][idx]

    people = rng.choice(panel.donors[pop], 2 * n, replace=False)
    copies = panel.h[idx[:, None], people, rng.integers(0, 2, size=2 * n)]

    # Select secondary pattern (symmetrizing partner 1 vs partner n-1 for opposite crossover)
    if b_kind == "opposite":
        alt_pat = pat_list[1] if (rep % 2 == 0) else pat_list[2]
        use_pats = [pat_list[0], alt_pat]
    else:
        use_pats = pat_list
    labels = np.array([[[ord(v) - 65 for v in pair] for pair in row] for row in use_pats])

    h = copies[:, labels[0]].copy()
    side = "none"
    b_frac = float("nan")
    s_frac = float("nan")

    if multi_mode == "double_switch":
        # Two phase switches at 0.30 and 0.70 inside continuous sharing
        s1, s2 = 0.30 + rng.uniform(-0.04, 0.04), 0.70 + rng.uniform(-0.04, 0.04)
        sw_mask = (x >= s1) & (x < s2)
        s_frac = s1
        has_switch = True
    elif multi_mode == "internal_core":
        # Internal shared core [0.25, 0.75] flanked by drop_last on both ends
        b1, b2 = 0.25 + rng.uniform(-0.04, 0.04), 0.75 + rng.uniform(-0.04, 0.04)
        outside = (x < b1) | (x >= b2)
        h[outside] = copies[outside][:, labels[1]]
        b_frac = b1
        side = "core"
        sw_mask = np.zeros(len(idx), dtype=bool)
    else:
        if len(labels) > 1:
            side = "left" if (rep % 2 == 0) else "right"
            if fixed_delta_cm is not None:
                center = 0.5 + rng.uniform(-0.25, 0.25) / length
                half_d = 0.5 * fixed_delta_cm / length
                b_frac = float(np.clip(center - half_d, 0.15, 0.85))
                s_frac = float(np.clip(center + half_d, 0.15, 0.85))
            else:
                b_frac = float(rng.uniform(0.25, 0.75))
                if has_switch:
                    s_frac = float(rng.uniform(0.25, 0.75))
            swap = (x >= b_frac) if side == "left" else (x < b_frac)
            h[swap] = copies[swap][:, labels[1]]
        elif has_switch:
            s_frac = float(rng.uniform(0.25, 0.75))
        sw_mask = (x >= s_frac) if has_switch else np.zeros(len(idx), dtype=bool)

    dir0 = int(rng.integers(2))
    dir1 = int(rng.integers(2))
    rand, missing = rng.random((2, len(idx), n))
    errors = rng.random(h.shape)
    y = _encode_obs(
        h,
        layout,
        rand,
        missing,
        errors,
        dir0 ^ sw_mask,
        np.full(len(idx), dir1, dtype=bool),
        avail=avail,
        err_rate=err_rate,
    )

    freq = panel.refs[pop][idx]
    if ref_mode == "shifted":
        f = 0.5 * (freq + panel.pooled[idx])
    elif ref_mode == "distant":
        f = panel.pooled[idx]
    else:
        f = freq

    return dict(
        y=y,
        f=f,
        tv=tv,
        x=x,
        count=count,
        copies=copies,
        start=start,
        B=B,
        side=side,
        b_frac=b_frac,
        s_frac=s_frac,
        case_name=case_name,
        truth_class=truth_class,
        b_kind=b_kind,
        has_switch=has_switch,
    )


def _cal_worker(args):
    """Collect raw bin evidence on TRAIN for hyperparameter and cutoff selection."""
    pop, length, layout, spec, reps = args
    m = factored_model(layout)
    rows = []
    for rep in range(reps):
        d = draw_trial(PANEL, pop, length, layout, spec, rep)
        c = d["count"]
        counts, elig, E = m.evidence(d["y"][:c], d["f"][:c], d["tv"][:c], d["x"][:c], d["B"])
        s39_rec, _ = _s39_compare(layout, d["y"][:c], d["f"][:c], d["tv"][:c], d["x"][:c])
        E_all = E[0] + E[1]
        # Evaluate sumprod across TAU_GRID on E_all for out-of-pop NLL calibration
        tau_posts = {}
        for tau in TAU_GRID:
            sp = m.sumprod(E_all, length, tau=tau)
            tau_posts[tau] = (sp["post"], sp["full_margin"])
        rows.append(
            dict(
                pop=pop,
                length=length,
                layout=layout,
                case=d["case_name"],
                truth_class=d["truth_class"],
                b_kind=d["b_kind"],
                side=d["side"],
                b_frac=d["b_frac"],
                s_frac=d["s_frac"],
                identifiable=_is_identifiable(
                    d["truth_class"], d["b_kind"], d["side"], d["b_frac"], d["s_frac"]
                ),
                rep=rep,
                eligible=int(elig),
                ts=int(counts[0].sum()),
                tv=int(counts[1].sum()),
                E=E,
                tau_posts=tau_posts,
                s39_phase=s39_rec["phase"],
                s39_fixed=s39_rec["fixed"],
                s39_unordered=s39_rec["unordered"],
            )
        )
    return rows


def _cal_eval_worker(args):
    """Score TRAIN trials at frozen (tau, pen, rho) for cutoff and threshold selection."""
    pop, length, layout, spec, reps, tau, pen_b, pen_s, rho_z, rho_phi = args
    m = factored_model(layout)
    out = []
    for rep in range(reps):
        d = draw_trial(PANEL, pop, length, layout, spec, rep)
        c = d["count"]
        counts, elig, E = m.evidence(d["y"][:c], d["f"][:c], d["tv"][:c], d["x"][:c], d["B"])
        s39_rec, _ = _s39_compare(layout, d["y"][:c], d["f"][:c], d["tv"][:c], d["x"][:c])
        sp_all = m.sumprod(E[0] + E[1], length, tau=tau)
        sp_ts = m.sumprod(E[0], length, tau=tau)
        sp_tv = m.sumprod(E[1], length, tau=tau)
        vt_all = m.viterbi_dp(E[0] + E[1], length, pen_b=pen_b, pen_s=pen_s, tau=tau)
        vt_ts = m.viterbi_dp(E[0], length, pen_b=pen_b, pen_s=pen_s, tau=tau)
        vt_tv = m.viterbi_dp(E[1], length, pen_b=pen_b, pen_s=pen_s, tau=tau)
        fh_all = m.fhmm(E[0] + E[1], length, rho_z=rho_z, rho_phi=rho_phi, tau=tau)
        fh_ts = m.fhmm(E[0], length, rho_z=rho_z, rho_phi=rho_phi, tau=tau)
        fh_tv = m.fhmm(E[1], length, rho_z=rho_z, rho_phi=rho_phi, tau=tau)

        out.append(
            dict(
                pop=pop,
                length=length,
                layout=layout,
                case=d["case_name"],
                truth_class=d["truth_class"],
                identifiable=_is_identifiable(
                    d["truth_class"], d["b_kind"], d["side"], d["b_frac"], d["s_frac"]
                ),
                rep=rep,
                eligible=int(elig),
                sumprod=round(min(sp_ts["full_margin"], sp_tv["full_margin"]), 7) if elig else "NA",
                viterbi=round(min(vt_ts["full_margin"], vt_tv["full_margin"]), 7) if elig else "NA",
                fhmm=round(min(fh_ts["full_margin"], fh_tv["full_margin"]), 7) if elig else "NA",
                s39_phase=s39_rec["phase"],
                s39_fixed=s39_rec["fixed"],
                s39_unordered=s39_rec["unordered"],
                sp_map=sp_all["map_class"],
                sp_prob=round(sp_all["map_prob"], 6),
                sp_ts_p=round(sp_ts["post"][sp_all["map_class"]], 6),
                sp_tv_p=round(sp_tv["post"][sp_all["map_class"]], 6),
                vt_map=vt_all["map_class"],
                fh_map=fh_all["map_class"],
            )
        )
    return out


def _pick_cutoff(valid_rows, method, lo_step=-10, hi_step=60):
    scores = np.array([float(r[method]) for r in valid_rows])
    truth = np.array([r["truth_class"] in FULL_CLASSES for r in valid_rows])
    for step in range(lo_step, hi_step + 1):
        cut = step / 2.0
        hit = scores > cut
        calls = int(hit.sum())
        wrong = int((hit & ~truth).sum())
        if calls >= 20 and 20 * (wrong + 1) <= calls + 1:
            return cut, calls, wrong
    return "abstain", 0, 0


def run_calibrate(a):
    global PANEL
    PANEL = Panel(a.inputs, a.panel)
    a.out.mkdir(exist_ok=True, parents=True)
    for layout in LAYOUTS:
        factored_model(layout)

    # Step 1: Collect calibration evidence and sweep tau (strictly on TRAIN = JPT, TSI)
    jobs = [
        (pop, length, layout, spec, a.reps)
        for pop, length, layout in product(TRAIN, LENGTHS, LAYOUTS)
        for spec in scenario_defs(len(layout))
    ]
    raw_rows = []
    with get_context("fork").Pool(a.workers) as pool:
        for i, chunk in enumerate(pool.imap(_cal_worker, jobs), 1):
            raw_rows.extend(chunk)
            if i % 60 == 0:
                print(f"cal_stage1 {i}/{len(jobs)}", flush=True)

    # Select tau per layout minimizing 5-class balanced NLL across TRAIN (identifiable trials)
    tau_sweep_rows = []
    chosen_tau = {}
    for layout in LAYOUTS:
        sub = [r for r in raw_rows if r["layout"] == layout and r["eligible"] and r["identifiable"]]
        # Weight each of the 5 truth classes equally so large background_subgroup count does not dominate
        cls_counts = {c: sum(1 for r in sub if r["truth_class"] == c) for c in HYPOTHESES}
        best_tau, best_nll = 1.0, float("inf")
        for tau in TAU_GRID:
            nll = 0.0
            brier = 0.0
            for r in sub:
                c = r["truth_class"]
                w = 1.0 / (5.0 * cls_counts[c])
                p_dict = r["tau_posts"][tau][0]
                p_true = max(p_dict[c], 1e-12)
                nll -= w * math.log(p_true)
                brier += w * sum((p_dict[k] - (1.0 if k == c else 0.0)) ** 2 for k in HYPOTHESES)
            tau_sweep_rows.append(
                dict(layout=layout, tau=tau, balanced_nll=round(nll, 6), balanced_brier=round(brier, 6))
            )
            if nll < best_nll:
                best_nll, best_tau = nll, tau
        chosen_tau[layout] = best_tau

    # Step 2: Select viterbi penalty & fhmm rate per layout on TRAIN using a subset of raw E
    chosen_pen = {}
    chosen_rho = {}
    for layout in LAYOUTS:
        m = factored_model(layout)
        tau = chosen_tau[layout]
        sub = [r for r in raw_rows if r["layout"] == layout and r["eligible"] and r["identifiable"]]
        # Viterbi penalty sweep (equal pen_b = pen_s = pen, fast < 1s)
        best_pen, best_acc = 4.0, -1.0
        cls_counts = {c: sum(1 for r in sub if r["truth_class"] == c) for c in HYPOTHESES}
        for pen in PEN_GRID:
            acc = 0.0
            for r in sub:
                vt = m.viterbi_dp(r["E"][0] + r["E"][1], r["length"], pen_b=pen, pen_s=pen, tau=tau)
                if vt["map_class"] == r["truth_class"]:
                    acc += 1.0 / (5.0 * cls_counts[r["truth_class"]])
            if acc > best_acc:
                best_acc, best_pen = acc, pen
        chosen_pen[layout] = best_pen

        # FHMM rate sweep on a stratified calibration subsample (up to 600 trials/layout)
        rng = np.random.default_rng(SEED + 901 + LAYOUTS.index(layout))
        sub_idx = rng.choice(len(sub), min(len(sub), 600), replace=False)
        sub_fh = [sub[i] for i in sub_idx]
        fh_counts = {c: max(1, sum(1 for r in sub_fh if r["truth_class"] == c)) for c in HYPOTHESES}
        best_rho, best_nll = 0.04, float("inf")
        for rho in RHO_GRID:
            nll = 0.0
            for r in sub_fh:
                fh = m.fhmm(r["E"][0] + r["E"][1], r["length"], rho_z=rho, rho_phi=rho, tau=tau)
                c = r["truth_class"]
                nll -= (1.0 / (5.0 * fh_counts[c])) * math.log(max(fh["post"][c], 1e-12))
            if nll < best_nll:
                best_nll, best_rho = nll, rho
        chosen_rho[layout] = best_rho

    # Drop heavy E tensors before stage 2
    del raw_rows

    # Step 3: Full TRAIN scoring at frozen hyperparameters to set cutoffs and unresolved thresholds
    jobs2 = [
        (
            pop,
            length,
            layout,
            spec,
            a.reps,
            chosen_tau[layout],
            chosen_pen[layout],
            chosen_pen[layout],
            chosen_rho[layout],
            chosen_rho[layout],
        )
        for pop, length, layout in product(TRAIN, LENGTHS, LAYOUTS)
        for spec in scenario_defs(len(layout))
    ]
    cal_rows = []
    with get_context("fork").Pool(a.workers) as pool:
        for i, chunk in enumerate(pool.imap(_cal_eval_worker, jobs2), 1):
            cal_rows.extend(chunk)
            if i % 60 == 0:
                print(f"cal_stage2 {i}/{len(jobs2)}", flush=True)

    # Select (theta_conf, theta_tv) per layout targeting >=90% resolved accuracy & >=50% coverage on TRAIN
    params_rows = []
    for layout in LAYOUTS:
        sub = [r for r in cal_rows if r["layout"] == layout and r["eligible"] and r["identifiable"]]
        best_pair = (0.70, 0.10, 0.0, 0.0)
        for tc in (0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90):
            for ttv in (0.05, 0.10, 0.15, 0.20):
                res = [
                    r
                    for r in sub
                    if r["sp_prob"] >= tc and r["sp_ts_p"] >= ttv and r["sp_tv_p"] >= ttv
                ]
                cov = len(res) / len(sub) if sub else 0.0
                acc = sum(1 for r in res if r["sp_map"] == r["truth_class"]) / len(res) if res else 0.0
                if acc >= 0.90 and cov >= 0.50:
                    if cov > best_pair[2]:
                        best_pair = (tc, ttv, cov, acc)
        if best_pair[2] == 0.0:
            # Fallback: highest resolved accuracy with >=50% coverage
            for tc in (0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80):
                for ttv in (0.05, 0.10):
                    res = [
                        r
                        for r in sub
                        if r["sp_prob"] >= tc and r["sp_ts_p"] >= ttv and r["sp_tv_p"] >= ttv
                    ]
                    cov = len(res) / len(sub) if sub else 0.0
                    acc = sum(1 for r in res if r["sp_map"] == r["truth_class"]) / len(res) if res else 0.0
                    if cov >= 0.50 and acc > best_pair[3]:
                        best_pair = (tc, ttv, cov, acc)
        params_rows.append(
            dict(
                layout=layout,
                tau=chosen_tau[layout],
                pen_b=chosen_pen[layout],
                pen_s=chosen_pen[layout],
                rho_z=chosen_rho[layout],
                rho_phi=chosen_rho[layout],
                theta_conf=best_pair[0],
                theta_tv=best_pair[1],
                cal_resolved_cov=round(best_pair[2], 6),
                cal_resolved_acc=round(best_pair[3], 6),
            )
        )

    # Whole-interval discovery cutoffs per (length, layout, method)
    cutoffs = []
    methods = ("sumprod", "viterbi", "fhmm", "s39_phase", "s39_fixed", "s39_unordered")
    for length, layout, method in product(LENGTHS, LAYOUTS, methods):
        grp = [r for r in cal_rows if r["length"] == length and r["layout"] == layout]
        valid = [r for r in grp if r["eligible"] and r[method] != "NA"]
        lo = 0 if method.startswith("s39_") else -10
        cut, calls, wrong = _pick_cutoff(valid, method, lo_step=lo, hi_step=60)
        cutoffs.append(
            dict(
                length=length,
                layout=layout,
                method=method,
                cutoff=cut,
                trials=len(grp),
                eligible=len(valid),
                calls=calls,
                wrong=wrong,
            )
        )

    save(a.out / "tau_sweep.tsv", tau_sweep_rows)
    save(a.out / "calibration_params.tsv", params_rows)
    save(a.out / "cutoffs.tsv", cutoffs)
    save(a.out / "calibration.tsv", cal_rows)
    print("Calibration frozen:", params_rows, flush=True)


def _eval_one(m, d, layout, length, params, *, need_alleles=True, run_s39=True, run_fhmm=True):
    c = d["count"]
    y, f, tv, x = d["y"], d["f"], d["tv"], d["x"]
    B = d["B"]
    tau = float(params["tau"])
    pen_b, pen_s = float(params["pen_b"]), float(params["pen_s"])
    rho_z, rho_phi = float(params["rho_z"]), float(params["rho_phi"])
    tc, ttv = float(params["theta_conf"]), float(params["theta_tv"])

    counts, elig, E = m.evidence(y[:c], f[:c], tv[:c], x[:c], B)
    E_all = E[0] + E[1]
    sp_all = m.sumprod(E_all, length, tau=tau, need_per_bin=need_alleles)
    sp_ts = m.sumprod(E[0], length, tau=tau)
    sp_tv = m.sumprod(E[1], length, tau=tau)
    # Also uncalibrated tau=1.0 posterior on E_all for uncertainty-calibration comparison
    sp_raw = m.sumprod(E_all, length, tau=1.0)

    vt_all = m.viterbi_dp(E_all, length, pen_b=pen_b, pen_s=pen_s, tau=tau)
    vt_ts = m.viterbi_dp(E[0], length, pen_b=pen_b, pen_s=pen_s, tau=tau)
    vt_tv = m.viterbi_dp(E[1], length, pen_b=pen_b, pen_s=pen_s, tau=tau)

    if run_fhmm:
        fh_all = m.fhmm(E_all, length, rho_z=rho_z, rho_phi=rho_phi, tau=tau)
        fh_ts = m.fhmm(E[0], length, rho_z=rho_z, rho_phi=rho_phi, tau=tau)
        fh_tv = m.fhmm(E[1], length, rho_z=rho_z, rho_phi=rho_phi, tau=tau)
    else:
        fh_all = fh_ts = fh_tv = None

    if run_s39:
        s39_rec, _ = _s39_compare(layout, y[:c], f[:c], tv[:c], x[:c])
    else:
        s39_rec = None

    sp_call = classify_event(sp_all["post"], sp_ts["post"], sp_tv["post"], elig, tc, ttv)
    fh_call = (
        classify_event(fh_all["post"], fh_ts["post"], fh_tv["post"], elig, tc, ttv)
        if fh_all is not None
        else "NA"
    )

    true_mask = _true_bin_mask(d["truth_class"], d["side"], d["b_frac"], B)
    sp_iou = _iou(sp_all["bin_common"] >= 0.5, true_mask)
    fh_iou = _iou(fh_all["bin_common"] >= 0.5, true_mask) if fh_all is not None else float("nan")
    s39_iou = _iou(_s39_mask(s39_rec, B), true_mask) if s39_rec is not None else float("nan")

    b_true_cm = d["b_frac"] * length if not math.isnan(d["b_frac"]) else float("nan")
    s_true_cm = d["s_frac"] * length if not math.isnan(d["s_frac"]) else float("nan")

    def _fmt(val):
        return "NA" if (val is None or (isinstance(val, float) and math.isnan(val))) else round(float(val), 6)

    # Choose relevant localization estimate for the trial's inferred / conditional event
    sp_b = sp_all["b_comb"] if d["truth_class"] == "combined" else sp_all["b_bound"]
    sp_s = sp_all["s_comb"] if d["truth_class"] == "combined" else sp_all["s_phase"]
    sp_b_any = sp_all["b_any"]
    sp_s_any = sp_all["s_any"]
    sp_side = "left" if sp_all["p_left_any"] >= 0.5 else "right"

    row = dict(
        case=d["case_name"],
        truth_class=d["truth_class"],
        b_kind=d["b_kind"],
        side=d["side"],
        b_cm=_fmt(b_true_cm),
        s_cm=_fmt(s_true_cm),
        delta_cm=_fmt(s_true_cm - b_true_cm) if (not math.isnan(b_true_cm) and not math.isnan(s_true_cm)) else "NA",
        shared_delta_cm=(
            _fmt((s_true_cm - b_true_cm) if d["side"] == "left" else (b_true_cm - s_true_cm))
            if (not math.isnan(b_true_cm) and not math.isnan(s_true_cm) and d["side"] in ("left", "right"))
            else "NA"
        ),
        identifiable=_is_identifiable(d["truth_class"], d["b_kind"], d["side"], d["b_frac"], d["s_frac"]),
        start=d["start"],
        ts=int(counts[0].sum()),
        tv=int(counts[1].sum()),
        eligible=int(elig),
        # Whole-interval scores (weaker class)
        sumprod=_fmt(min(sp_ts["full_margin"], sp_tv["full_margin"])) if elig else "NA",
        viterbi=_fmt(min(vt_ts["full_margin"], vt_tv["full_margin"])) if elig else "NA",
        fhmm=_fmt(min(fh_ts["full_margin"], fh_tv["full_margin"])) if (elig and fh_all) else "NA",
        s39_phase=s39_rec["phase"] if s39_rec else "NA",
        s39_fixed=s39_rec["fixed"] if s39_rec else "NA",
        s39_unordered=s39_rec["unordered"] if s39_rec else "NA",
        # 5-class predictions & posteriors
        sp_map=sp_all["map_class"],
        sp_call=sp_call,
        sp_prob=_fmt(sp_all["map_prob"]),
        sp_p_cont=_fmt(sp_all["post"]["continuous"]),
        sp_p_phase=_fmt(sp_all["post"]["phase_error"]),
        sp_p_bound=_fmt(sp_all["post"]["genuine_boundary"]),
        sp_p_comb=_fmt(sp_all["post"]["combined"]),
        sp_p_bg=_fmt(sp_all["post"]["background_subgroup"]),
        raw_map=sp_raw["map_class"],
        raw_prob=_fmt(sp_raw["map_prob"]),
        raw_p_cont=_fmt(sp_raw["post"]["continuous"]),
        raw_p_phase=_fmt(sp_raw["post"]["phase_error"]),
        raw_p_bound=_fmt(sp_raw["post"]["genuine_boundary"]),
        raw_p_comb=_fmt(sp_raw["post"]["combined"]),
        raw_p_bg=_fmt(sp_raw["post"]["background_subgroup"]),
        vt_map=vt_all["map_class"],
        vt_lead=_fmt(vt_all["lead"]),
        fh_map=fh_all["map_class"] if fh_all else "NA",
        fh_call=fh_call,
        fh_prob=_fmt(fh_all["map_prob"]) if fh_all else "NA",
        fh_exp_b=_fmt(fh_all["exp_boundaries"]) if fh_all else "NA",
        fh_exp_s=_fmt(fh_all["exp_switches"]) if fh_all else "NA",
        # Localization & credible intervals (cM)
        sp_side=sp_side,
        sp_b_map=_fmt(sp_b_any["map_cm"]),
        sp_b_lo=_fmt(sp_b_any["ci_lo"]),
        sp_b_hi=_fmt(sp_b_any["ci_hi"]),
        sp_b_cond=_fmt(sp_b["map_cm"]),
        sp_s_map=_fmt(sp_s_any["map_cm"]),
        sp_s_lo=_fmt(sp_s_any["ci_lo"]),
        sp_s_hi=_fmt(sp_s_any["ci_hi"]),
        sp_s_cond=_fmt(sp_s["map_cm"]),
        sp_p_sltb=_fmt(sp_all["ord_comb"]["s_lt_b"]),
        sp_p_seqb=_fmt(sp_all["ord_comb"]["s_eq_b"]),
        sp_p_sgtb=_fmt(sp_all["ord_comb"]["s_gt_b"]),
        vt_b_cm=_fmt(vt_all["b_comb_cm"] if vt_all["map_class"] == "combined" else vt_all["b_bound_cm"]),
        vt_s_cm=_fmt(vt_all["s_comb_cm"] if vt_all["map_class"] == "combined" else vt_all["s_phase_cm"]),
        vt_side=vt_all["side_comb"] if vt_all["map_class"] == "combined" else vt_all["side_bound"],
        fh_b_map=_fmt(fh_all["b_any"]["map_cm"]) if fh_all else "NA",
        fh_s_map=_fmt(fh_all["s_any"]["map_cm"]) if fh_all else "NA",
        s39_pooled=_fmt(s39_rec["pooled"]) if s39_rec else "NA",
        s39_cut=s39_rec["cut"] if s39_rec else "NA",
        s39_alt=s39_rec["alt"] if s39_rec else "NA",
        s39_altcut=s39_rec["altcut"] if s39_rec else "NA",
        # Interval recovery
        sp_iou=_fmt(sp_iou),
        fh_iou=_fmt(fh_iou),
        s39_iou=_fmt(s39_iou),
        sp_bin_brier=_fmt(float(np.mean((sp_all["bin_common"] - true_mask.astype(float)) ** 2))),
    )

    # Withheld-allele evaluation inside true shared region (bucket 2)
    alleles = []
    if need_alleles and d["truth_class"] in ("continuous", "phase_error", "genuine_boundary", "combined"):
        xh = x[c:]
        if d["truth_class"] in ("genuine_boundary", "combined"):
            in_shared = (xh < d["b_frac"]) if d["side"] == "left" else (xh >= d["b_frac"])
        else:
            in_shared = np.ones(len(xh), dtype=bool)
        if np.any(in_shared):
            t = d["copies"][c:, 0]
            het = (t != d["copies"][c:, 1]) & in_shared
            bin_fh = fh_all["bin_col0"] if fh_all is not None else sp_all["bin_col0"]
            for ar in allele_metrics(
                y[c:], layout, f[c:], tv[c:], xh, t, het, sp_all["bin_col0"], bin_fh, s39_rec
            ):
                alleles.append(ar)
    return row, alleles


def _test_worker(args):
    pop, length, layout, spec, reps, params = args
    m = factored_model(layout)
    rows, alleles = [], []
    for rep in range(reps):
        d = draw_trial(PANEL, pop, length, layout, spec, rep)
        r, al = _eval_one(m, d, layout, length, params, need_alleles=True, run_s39=True, run_fhmm=True)
        key = dict(pop=pop, length=length, layout=layout, rep=rep)
        rows.append(dict(**key, **r))
        for arow in al:
            alleles.append(dict(**key, case=d["case_name"], truth_class=d["truth_class"],
                                identifiable=r["identifiable"], **arow))
    return rows, alleles


def _sep_worker(args):
    pop, length, layout, b_kind, delta_cm, reps, params = args
    m = factored_model(layout)
    specs = {s[0]: s for s in scenario_defs(len(layout))}
    case_map = {"drop_last": "comb_drop", "opposite": "comb_opposite", "drop_p": "comb_drop_p"}
    spec = specs[case_map[b_kind]]
    rows = []
    seed_off = 50000 + int(round((delta_cm + 10.0) * 100))
    for rep in range(reps):
        d = draw_trial(
            PANEL, pop, length, layout, spec, rep, fixed_delta_cm=delta_cm, seed_offset=seed_off
        )
        r, _ = _eval_one(m, d, layout, length, params, need_alleles=False, run_s39=True, run_fhmm=True)
        rows.append(dict(pop=pop, length=length, layout=layout, target_delta_cm=delta_cm, rep=rep, **r))
    return rows


def _stress_worker(args):
    pop, length, layout, case_name, stress_spec, reps, params = args
    stress_name, avail, err_rate, ref_mode, density = stress_spec
    m = factored_model(layout)
    specs = {s[0]: s for s in scenario_defs(len(layout))}
    spec = specs[case_name]
    rows = []
    for rep in range(reps):
        d = draw_trial(
            PANEL,
            pop,
            length,
            layout,
            spec,
            rep,
            avail=avail,
            err_rate=err_rate,
            ref_mode=ref_mode,
            density=density,
            seed_offset=70000,
        )
        r, _ = _eval_one(m, d, layout, length, params, need_alleles=False, run_s39=True, run_fhmm=False)
        rows.append(dict(pop=pop, length=length, layout=layout, stress=stress_name, rep=rep, **r))
    return rows


def _multi_worker(args):
    pop, length, layout, multi_mode, reps, params = args
    m = factored_model(layout)
    specs = {s[0]: s for s in scenario_defs(len(layout))}
    spec = specs["common_sw"] if multi_mode == "double_switch" else specs["partial_drop"]
    rows = []
    for rep in range(reps):
        d = draw_trial(
            PANEL, pop, length, layout, spec, rep, multi_mode=multi_mode, seed_offset=90000
        )
        r, _ = _eval_one(m, d, layout, length, params, need_alleles=False, run_s39=True, run_fhmm=True)
        rows.append(dict(pop=pop, length=length, layout=layout, multi_mode=multi_mode, rep=rep, **r))
    return rows


def run_benchmark(a):
    """Wall-clock scaling benchmark: explicit enumeration vs DP vs sumprod vs FHMM."""
    rng = np.random.default_rng(SEED + 888)
    rows = []
    for layout in ("PDS", "PPS", "PDDS"):
        m = factored_model(layout)
        for B in (8, 20, 40, 80, 160):
            E = rng.normal(0.0, 0.2, size=(B, m.n_states, m.n_phi))
            reps = 5 if B <= 80 else 2
            t0 = time.perf_counter()
            for _ in range(reps):
                m.sumprod(E, B * BIN_CM, tau=0.5, need_per_bin=True)
            t_sp = (time.perf_counter() - t0) / reps * 1e3

            t0 = time.perf_counter()
            for _ in range(reps):
                m.viterbi_dp(E, B * BIN_CM, tau=0.5)
            t_vt = (time.perf_counter() - t0) / reps * 1e3

            t0 = time.perf_counter()
            for _ in range(reps):
                m.fhmm(E, B * BIN_CM, tau=0.5)
            t_fh = (time.perf_counter() - t0) / reps * 1e3

            enum_reps = 2 if (B <= 80 or layout != "PDDS") else 1
            t0 = time.perf_counter()
            for _ in range(enum_reps):
                m.enum_combined(E, tau=0.5, mode="sumprod")
            t_en = (time.perf_counter() - t0) / enum_reps * 1e3

            rows.append(
                dict(
                    layout=layout,
                    n_states=m.n_states,
                    n_phi=m.n_phi,
                    bins=B,
                    span_cm=round(B * BIN_CM, 3),
                    sumprod_ms=round(t_sp, 3),
                    viterbi_ms=round(t_vt, 3),
                    fhmm_ms=round(t_fh, 3),
                    enum_ms=round(t_en, 3),
                    speedup_sp=round(t_en / t_sp, 2),
                    speedup_vt=round(t_en / t_vt, 2),
                )
            )
    a.out.mkdir(exist_ok=True, parents=True)
    save(a.out / "algorithm_timing.tsv", rows)
    for r in rows:
        print(r, flush=True)


def run_test(a):
    global PANEL
    PANEL = Panel(a.inputs, a.panel)
    require((a.out / "calibration_params.tsv").is_file(), "calibration_params.tsv required first")
    require((a.out / "cutoffs.tsv").is_file(), "cutoffs.tsv required first")
    params = {r["layout"]: r for r in read(a.out / "calibration_params.tsv")}
    for layout in LAYOUTS:
        factored_model(layout)

    # 1. Main held-out evaluation suite
    jobs = [
        (pop, length, layout, spec, a.reps, params[layout])
        for pop, length, layout in product(TEST, LENGTHS, LAYOUTS)
        for spec in scenario_defs(len(layout))
    ]
    trials, alleles = [], []
    t0 = time.perf_counter()
    with get_context("fork").Pool(a.workers) as pool:
        for i, (r_chunk, a_chunk) in enumerate(pool.imap(_test_worker, jobs), 1):
            trials.extend(r_chunk)
            alleles.extend(a_chunk)
            if i % 100 == 0:
                print(f"test_main {i}/{len(jobs)} ({time.perf_counter()-t0:.1f}s)", flush=True)
    save(a.out / "trials.tsv", trials)
    save(a.out / "alleles.tsv", alleles)
    print(f"Saved trials ({len(trials)}) and alleles ({len(alleles)}) in {time.perf_counter()-t0:.1f}s", flush=True)

    # 2. Stratified separation & ordering sweep
    t0 = time.perf_counter()
    sep_jobs = []
    for pop, length, layout, b_kind in product(TEST, LENGTHS, LAYOUTS, ("drop_last", "opposite", "drop_p")):
        deltas = (-2.0, -1.0, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0, 2.0)
        if length == 10:
            deltas = (-4.0,) + deltas + (4.0,)
        for dcm in deltas:
            sep_jobs.append((pop, length, layout, b_kind, dcm, a.sep_reps, params[layout]))
    sep_rows = []
    with get_context("fork").Pool(a.workers) as pool:
        for i, chunk in enumerate(pool.imap(_sep_worker, sep_jobs), 1):
            sep_rows.extend(chunk)
            if i % 150 == 0:
                print(f"test_sep {i}/{len(sep_jobs)} ({time.perf_counter()-t0:.1f}s)", flush=True)
    save(a.out / "separation.tsv", sep_rows)
    print(f"Saved separation ({len(sep_rows)}) in {time.perf_counter()-t0:.1f}s", flush=True)

    # 3. Multi-event FHMM comparison (2 phase switches & internal shared core)
    t0 = time.perf_counter()
    multi_jobs = [
        (pop, length, layout, mode, a.reps, params[layout])
        for pop, length, layout, mode in product(TEST, LENGTHS, LAYOUTS, ("double_switch", "internal_core"))
    ]
    multi_rows = []
    with get_context("fork").Pool(a.workers) as pool:
        for chunk in pool.imap(_multi_worker, multi_jobs):
            multi_rows.extend(chunk)
    save(a.out / "multi_event.tsv", multi_rows)
    print(f"Saved multi_event ({len(multi_rows)}) in {time.perf_counter()-t0:.1f}s", flush=True)

    # 4. Paired stress & sensitivity grid across primary layouts
    t0 = time.perf_counter()
    stress_cases = (
        "common",
        "common_sw",
        "partial_drop",
        "partial_opposite",
        "comb_drop",
        "comb_opposite",
        "background",
        "drop2",
        "bridge0",
    )
    stress_jobs = [
        (pop, length, layout, case_name, s_spec, a.stress_reps, params[layout])
        for pop, length, layout, case_name, s_spec in product(
            TEST, LENGTHS, PRIMARY_LAYOUTS, stress_cases, STRESS_SPECS
        )
    ]
    stress_rows = []
    with get_context("fork").Pool(a.workers) as pool:
        for i, chunk in enumerate(pool.imap(_stress_worker, stress_jobs), 1):
            stress_rows.extend(chunk)
            if i % 250 == 0:
                print(f"test_stress {i}/{len(stress_jobs)} ({time.perf_counter()-t0:.1f}s)", flush=True)
    save(a.out / "stress.tsv", stress_rows)
    print(f"Saved stress ({len(stress_rows)}) in {time.perf_counter()-t0:.1f}s", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["calibrate", "test", "benchmark"])
    ap.add_argument("inputs", type=Path)
    ap.add_argument("panel", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--workers", type=int, default=12, choices=range(1, 17))
    ap.add_argument("--reps", type=int, default=60)
    ap.add_argument("--sep-reps", type=int, default=25)
    ap.add_argument("--stress-reps", type=int, default=30)
    a = ap.parse_args()
    if a.mode == "benchmark":
        run_benchmark(a)
    elif a.mode == "calibrate":
        run_calibrate(a)
    else:
        run_test(a)


if __name__ == "__main__":
    main()
