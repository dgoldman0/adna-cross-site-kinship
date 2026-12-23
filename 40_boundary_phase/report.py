"""Aggregate all Study 40 simulation, empirical, and historical summaries (stdlib only)."""
import argparse
from collections import Counter, defaultdict
import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
HYPOTHESES = (
    "continuous",
    "phase_error",
    "genuine_boundary",
    "combined",
    "background_subgroup",
)
CLASSES = HYPOTHESES + ("unresolved",)
FULL_CLASSES = ("continuous", "phase_error")
WHOLE_METHODS = ("sumprod", "viterbi", "fhmm", "s39_phase", "s39_fixed", "s39_unordered")


def read_tsv(folder, name):
    p = folder / f"{name}.tsv"
    if not p.is_file():
        return []
    with p.open(newline="", encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(folder, name, rows):
    if not rows:
        return
    with (folder / f"{name}.tsv").open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def group_by(rows, *keys):
    d = defaultdict(list)
    for r in rows:
        d[tuple(r[k] for k in keys)].append(r)
    for k, v in sorted(d.items()):
        yield dict(zip(keys, k)), v


def ratio(a, b):
    return round(a / b, 7) if b else "NA"


def wilson_ci(k, n):
    if n == 0:
        return "NA", "NA"
    z = 1.95996398454
    mid = (k + z * z / 2.0) / (n + z * z)
    span = z * math.sqrt(k * (n - k) / n + z * z / 4.0) / (n + z * z)
    return round(max(0.0, mid - span), 7), round(min(1.0, mid + span), 7)


def mean_std(vals):
    if not vals:
        return "NA", "NA"
    m = math.fsum(vals) / len(vals)
    if len(vals) < 2:
        return round(m, 6), 0.0
    v = math.fsum((x - m) ** 2 for x in vals) / (len(vals) - 1)
    return round(m, 6), round(math.sqrt(max(0.0, v)), 6)


def median(vals):
    if not vals:
        return "NA"
    s = sorted(vals)
    n = len(s)
    return round(s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2]), 6)


def mark_whole_hits(rows, cuts):
    for r in rows:
        for m in WHOLE_METHODS:
            c = cuts.get((str(r["length"]), r["layout"], m), "abstain")
            val = r.get(m, "NA")
            r[m + "_hit"] = (
                r.get("eligible") == "1" and val != "NA" and c != "abstain" and float(val) > float(c)
            )


def _whole_rates(rows, method):
    pos = sum(r["truth_class"] in FULL_CLASSES for r in rows)
    tp = sum(r[method + "_hit"] and r["truth_class"] in FULL_CLASSES for r in rows)
    calls = sum(r[method + "_hit"] for r in rows)
    fp = calls - tp
    fp_partial = sum(
        r[method + "_hit"] and r["truth_class"] in ("genuine_boundary", "combined") for r in rows
    )
    a, b = wilson_ci(tp, pos)
    c, d = wilson_ci(fp, calls)
    return dict(
        method=method,
        trials=len(rows),
        eligible=sum(r["eligible"] == "1" for r in rows),
        positives=pos,
        recovered=tp,
        calls=calls,
        wrong=fp,
        wrong_partial=fp_partial,
        recall=ratio(tp, pos),
        recall_lo=a,
        recall_hi=b,
        fdf=ratio(fp, calls),
        fdf_lo=c,
        fdf_hi=d,
    )


def _classification_metrics(rows, pred_col, truth_col="truth_class"):
    """5-class accuracy, resolved accuracy, macro-F1, and boundary-vs-phase confusion."""
    n = len(rows)
    if n == 0:
        return {}
    resolved = [r for r in rows if r[pred_col] != "unresolved" and r[pred_col] != "NA"]
    n_res = len(resolved)
    ok_all = sum(r[pred_col] == r[truth_col] for r in rows)
    ok_res = sum(r[pred_col] == r[truth_col] for r in resolved)

    # Macro-F1 across the 5 hypotheses (on all rows, treating unresolved as false negative)
    f1s = []
    for cls in HYPOTHESES:
        tp = sum(r[pred_col] == cls and r[truth_col] == cls for r in rows)
        fp = sum(r[pred_col] == cls and r[truth_col] != cls for r in rows)
        fn = sum(r[pred_col] != cls and r[truth_col] == cls for r in rows)
        denom = 2 * tp + fp + fn
        f1s.append((2 * tp / denom) if denom else 0.0)

    # Specific boundary <-> phase confusion rates
    n_pe = sum(r[truth_col] == "phase_error" for r in rows)
    pe_as_bd = sum(r[truth_col] == "phase_error" and r[pred_col] == "genuine_boundary" for r in rows)
    n_bd = sum(r[truth_col] == "genuine_boundary" for r in rows)
    bd_as_pe = sum(r[truth_col] == "genuine_boundary" and r[pred_col] == "phase_error" for r in rows)
    bd_as_cont = sum(r[truth_col] == "genuine_boundary" and r[pred_col] == "continuous" for r in rows)
    n_comb = sum(r[truth_col] == "combined" for r in rows)
    comb_ok = sum(r[truth_col] == "combined" and r[pred_col] == "combined" for r in rows)
    comb_as_pe = sum(r[truth_col] == "combined" and r[pred_col] == "phase_error" for r in rows)
    comb_as_bd = sum(r[truth_col] == "combined" and r[pred_col] == "genuine_boundary" for r in rows)

    acc_lo, acc_hi = wilson_ci(ok_all, n)
    res_lo, res_hi = wilson_ci(ok_res, n_res)
    return dict(
        trials=n,
        resolved=n_res,
        resolved_rate=ratio(n_res, n),
        unresolved_rate=ratio(n - n_res, n),
        acc_all=ratio(ok_all, n),
        acc_all_lo=acc_lo,
        acc_all_hi=acc_hi,
        acc_resolved=ratio(ok_res, n_res),
        acc_res_lo=res_lo,
        acc_res_hi=res_hi,
        macro_f1=round(sum(f1s) / len(f1s), 6),
        pe_as_bd=ratio(pe_as_bd, n_pe),
        bd_as_pe=ratio(bd_as_pe, n_bd),
        bd_as_cont=ratio(bd_as_cont, n_bd),
        comb_recall=ratio(comb_ok, n_comb),
        comb_as_pe=ratio(comb_as_pe, n_comb),
        comb_as_bd=ratio(comb_as_bd, n_comb),
    )


def _calibration_metrics(rows, prefix):
    """ECE (10 bins), multiclass Brier score, and multiclass NLL."""
    elig = [r for r in rows if r["eligible"] == "1" and r["identifiable"] == "1"]
    if not elig:
        return dict(n=0, ece="NA", brier="NA", nll="NA", top_acc="NA", mean_conf="NA")
    p_cols = [f"{prefix}_p_{short}" for short in ("cont", "phase", "bound", "comb", "bg")]
    bins = [[] for _ in range(10)]
    brier_sum = 0.0
    nll_sum = 0.0
    conf_sum = 0.0
    ok_sum = 0
    for r in elig:
        probs = [float(r[c]) for c in p_cols]
        t_idx = HYPOTHESES.index(r["truth_class"])
        brier_sum += sum((probs[i] - (1.0 if i == t_idx else 0.0)) ** 2 for i in range(5))
        nll_sum -= math.log(max(probs[t_idx], 1e-12))
        top_i = max(range(5), key=lambda i: probs[i])
        conf = probs[top_i]
        ok = int(top_i == t_idx)
        conf_sum += conf
        ok_sum += ok
        bi = min(9, int(conf * 10.0))
        bins[bi].append((conf, ok))
    n = len(elig)
    ece = 0.0
    for b in bins:
        if not b:
            continue
        avg_c = sum(c for c, _ in b) / len(b)
        avg_a = sum(a for _, a in b) / len(b)
        ece += (len(b) / n) * abs(avg_a - avg_c)
    return dict(
        n=n,
        ece=round(ece, 6),
        brier=round(brier_sum / n, 6),
        nll=round(nll_sum / n, 6),
        top_acc=round(ok_sum / n, 6),
        mean_conf=round(conf_sum / n, 6),
    )


def _loc_stats(rows, kind):
    """Localization accuracy (<=0.5 cM, <=0.25 cM, MAE, median, 90% CI coverage) for b or s."""
    n = len(rows)
    if n == 0:
        return {}
    if kind == "boundary":
        sp_errs, vt_errs, fh_errs, s39_errs = [], [], [], []
        sp_ok05 = sp_ok025 = sp_side_ok = sp_ci_in = 0
        vt_ok05 = fh_ok05 = s39_ok05 = 0
        ci_widths = []
        for r in rows:
            b_true = float(r["b_cm"])
            side_true = r["side"]
            length = float(r["length"])
            # sumprod: require boundary-supporting class (genuine_boundary or combined) AND right side
            sp_is_b = r["sp_map"] in ("genuine_boundary", "combined")
            if r["sp_b_map"] != "NA":
                err = abs(float(r["sp_b_map"]) - b_true)
                sp_errs.append(err)
                if sp_is_b and r["sp_side"] == side_true:
                    sp_side_ok += 1
                    if err <= 0.5 + 1e-9:
                        sp_ok05 += 1
                    if err <= 0.25 + 1e-9:
                        sp_ok025 += 1
                lo, hi = float(r["sp_b_lo"]), float(r["sp_b_hi"])
                ci_widths.append(hi - lo)
                if lo - 1e-9 <= b_true <= hi + 1e-9:
                    sp_ci_in += 1
            if r["vt_b_cm"] != "NA":
                err = abs(float(r["vt_b_cm"]) - b_true)
                vt_errs.append(err)
                if r["vt_map"] in ("genuine_boundary", "combined") and r["vt_side"] == side_true and err <= 0.5 + 1e-9:
                    vt_ok05 += 1
            if r.get("fh_b_map", "NA") != "NA":
                err = abs(float(r["fh_b_map"]) - b_true)
                fh_errs.append(err)
                if r["fh_map"] in ("genuine_boundary", "combined") and err <= 0.5 + 1e-9:
                    fh_ok05 += 1
            if r.get("s39_alt", "NA") != "NA":
                s39_b = int(r["s39_altcut"]) * length / 8.0
                if float(r["s39_pooled"]) < 0 and r["s39_alt"] == side_true:
                    err = abs(s39_b - b_true)
                    s39_errs.append(err)
                    if err <= 0.5 + 1e-9:
                        s39_ok05 += 1
        lo, hi = wilson_ci(sp_ok05, n)
        return dict(
            n=n,
            sp_side_rate=ratio(sp_side_ok, n),
            sp_ok05=ratio(sp_ok05, n),
            sp_ok05_lo=lo,
            sp_ok05_hi=hi,
            sp_ok025=ratio(sp_ok025, n),
            sp_mae=mean_std(sp_errs)[0],
            sp_med=median(sp_errs),
            sp_ci90_cov=ratio(sp_ci_in, len(ci_widths)),
            sp_ci90_width=mean_std(ci_widths)[0],
            vt_ok05=ratio(vt_ok05, n),
            fh_ok05=ratio(fh_ok05, n),
            s39_ok05=ratio(s39_ok05, n),
            sp_iou=mean_std([float(r["sp_iou"]) for r in rows if r["sp_iou"] != "NA"])[0],
            s39_iou=mean_std([float(r["s39_iou"]) for r in rows if r.get("s39_iou", "NA") != "NA"])[0],
        )
    else:
        sp_errs, vt_errs, fh_errs = [], [], []
        sp_ok05 = sp_ok025 = sp_ci_in = vt_ok05 = fh_ok05 = s39_ok05 = 0
        ci_widths = []
        for r in rows:
            s_true = float(r["s_cm"])
            length = float(r["length"])
            sp_is_s = r["sp_map"] in ("phase_error", "combined")
            if r["sp_s_map"] != "NA":
                err = abs(float(r["sp_s_map"]) - s_true)
                sp_errs.append(err)
                if sp_is_s:
                    if err <= 0.5 + 1e-9:
                        sp_ok05 += 1
                    if err <= 0.25 + 1e-9:
                        sp_ok025 += 1
                lo, hi = float(r["sp_s_lo"]), float(r["sp_s_hi"])
                ci_widths.append(hi - lo)
                if lo - 1e-9 <= s_true <= hi + 1e-9:
                    sp_ci_in += 1
            if r["vt_s_cm"] != "NA":
                err = abs(float(r["vt_s_cm"]) - s_true)
                vt_errs.append(err)
                if r["vt_map"] in ("phase_error", "combined") and err <= 0.5 + 1e-9:
                    vt_ok05 += 1
            if r.get("fh_s_map", "NA") != "NA":
                err = abs(float(r["fh_s_map"]) - s_true)
                fh_errs.append(err)
                if r["fh_map"] in ("phase_error", "combined") and err <= 0.5 + 1e-9:
                    fh_ok05 += 1
            if r.get("s39_cut", "NA") != "NA":
                if int(r["s39_cut"]) > 0 and float(r["s39_pooled"]) > 0:
                    s39_s = int(r["s39_cut"]) * length / 8.0
                    if abs(s39_s - s_true) <= 0.5 + 1e-9:
                        s39_ok05 += 1
        lo, hi = wilson_ci(sp_ok05, n)
        return dict(
            n=n,
            sp_ok05=ratio(sp_ok05, n),
            sp_ok05_lo=lo,
            sp_ok05_hi=hi,
            sp_ok025=ratio(sp_ok025, n),
            sp_mae=mean_std(sp_errs)[0],
            sp_med=median(sp_errs),
            sp_ci90_cov=ratio(sp_ci_in, len(ci_widths)),
            sp_ci90_width=mean_std(ci_widths)[0],
            vt_ok05=ratio(vt_ok05, n),
            fh_ok05=ratio(fh_ok05, n),
            s39_ok05=ratio(s39_ok05, n),
        )


def build_all(folder):
    cuts = {
        (r["length"], r["layout"], r["method"]): r["cutoff"]
        for r in read_tsv(folder, "cutoffs")
    }
    trials = read_tsv(folder, "trials")
    alleles = read_tsv(folder, "alleles")
    sep = read_tsv(folder, "separation")
    stress = read_tsv(folder, "stress")
    multi = read_tsv(folder, "multi_event")
    emp_grid = read_tsv(folder, "emp_grid")
    emp_xo = read_tsv(folder, "emp_crossovers")
    emp_ctrl = read_tsv(folder, "emp_controls")
    emp_trans = read_tsv(folder, "emp_transmissions")
    emp_anc = read_tsv(folder, "emp_ancibd")
    families = read_tsv(folder, "families")
    tarrega = read_tsv(folder, "tarrega_challenges")

    out = defaultdict(list)

    if trials:
        mark_whole_hits(trials, cuts)

        # 1. Whole-interval discovery performance vs Study 39
        for k, g in group_by(trials, "layout", "length"):
            for m in WHOLE_METHODS:
                out["whole_interval"].append(dict(**k, **_whole_rates(g, m)))
            # Paired comparison sumprod vs s39_phase and s39_unordered
            pos = [r for r in g if r["truth_class"] in FULL_CLASSES]
            n_pos = len(pos)
            for base_m in ("s39_phase", "s39_unordered"):
                gained = sum(r["sumprod_hit"] and not r[base_m + "_hit"] for r in pos)
                lost = sum(not r["sumprod_hit"] and r[base_m + "_hit"] for r in pos)
                diff = (gained - lost) / n_pos if n_pos else 0.0
                se = math.sqrt(max(0.0, (gained + lost) / n_pos - diff * diff) / max(1, n_pos - 1)) if n_pos > 1 else 0.0
                out["whole_paired"].append(
                    dict(
                        **k,
                        comparator=base_m,
                        positives=n_pos,
                        gained=gained,
                        lost=lost,
                        diff=round(diff, 7),
                        diff_lo=round(diff - 1.96 * se, 7),
                        diff_hi=round(diff + 1.96 * se, 7),
                    )
                )

        # 2. 5-class event classification (overall, identifiable-only, and per-method)
        for subset_name, sub_fn in (("all", lambda r: True), ("identifiable", lambda r: r["identifiable"] == "1")):
            sub = [r for r in trials if sub_fn(r)]
            for k, g in group_by(sub, "layout", "length"):
                for mname, col in (
                    ("sumprod_call", "sp_call"),
                    ("sumprod_map", "sp_map"),
                    ("viterbi_map", "vt_map"),
                    ("fhmm_call", "fh_call"),
                    ("fhmm_map", "fh_map"),
                ):
                    out["event_classification"].append(
                        dict(subset=subset_name, **k, method=mname, **_classification_metrics(g, col))
                    )
            # Population-level breakdown for sumprod_call and sumprod_map
            for k, g in group_by(sub, "layout", "length", "pop"):
                out["population_breakdown"].append(
                    dict(subset=subset_name, **k, method="sumprod_call", **_classification_metrics(g, "sp_call"))
                )

        # 3. Confusion matrices (sumprod_call & sumprod_map, identifiable & all)
        for subset_name, sub_fn in (("identifiable", lambda r: r["identifiable"] == "1"), ("all", lambda r: True)):
            sub = [r for r in trials if sub_fn(r)]
            for k, g in group_by(sub, "layout", "length", "truth_class"):
                c_call = Counter(r["sp_call"] for r in g)
                c_map = Counter(r["sp_map"] for r in g)
                row_c = dict(subset=subset_name, mode="call", **k, n=len(g))
                row_m = dict(subset=subset_name, mode="map", **k, n=len(g))
                for cls in CLASSES:
                    row_c["pred_" + cls] = c_call[cls]
                    row_m["pred_" + cls] = c_map[cls]
                out["confusion"].append(row_c)
                out["confusion"].append(row_m)

        # 4. Localization summary on main random-position trials
        for k, g in group_by(trials, "layout", "length", "truth_class", "b_kind"):
            if k["truth_class"] in ("genuine_boundary", "combined"):
                out["localization_boundary"].append(dict(**k, identifiable="all", **_loc_stats(g, "boundary")))
                gi = [r for r in g if r["identifiable"] == "1"]
                if len(gi) != len(g) and gi:
                    out["localization_boundary"].append(dict(**k, identifiable="1", **_loc_stats(gi, "boundary")))
            if k["truth_class"] in ("phase_error", "combined"):
                out["localization_switch"].append(dict(**k, identifiable="all", **_loc_stats(g, "switch")))
                gi = [r for r in g if r["identifiable"] == "1"]
                if len(gi) != len(g) and gi:
                    out["localization_switch"].append(dict(**k, identifiable="1", **_loc_stats(gi, "switch")))

        # 5. Uncertainty calibration (calibrated tau vs raw tau=1.0, plus reliability curve)
        for k, g in group_by(trials, "layout", "length"):
            out["uncertainty_calibration"].append(dict(**k, variant="calibrated", **_calibration_metrics(g, "sp")))
            out["uncertainty_calibration"].append(dict(**k, variant="raw_tau1", **_calibration_metrics(g, "raw")))
        # 10-bin reliability table pooled across lengths per layout
        for k, g in group_by([r for r in trials if r["eligible"] == "1" and r["identifiable"] == "1"], "layout"):
            for variant, pref in (("calibrated", "sp"), ("raw_tau1", "raw")):
                p_cols = [f"{pref}_p_{short}" for short in ("cont", "phase", "bound", "comb", "bg")]
                buckets = defaultdict(list)
                for r in g:
                    probs = [float(r[c]) for c in p_cols]
                    ti = HYPOTHESES.index(r["truth_class"])
                    pi = max(range(5), key=lambda i: probs[i])
                    bi = min(9, int(probs[pi] * 10.0))
                    buckets[bi].append((probs[pi], int(pi == ti)))
                for bi in range(10):
                    pts = buckets[bi]
                    n_b = len(pts)
                    out["reliability_bins"].append(
                        dict(
                            **k,
                            variant=variant,
                            bin_idx=bi,
                            bin_lo=round(bi * 0.1, 1),
                            bin_hi=round((bi + 1) * 0.1, 1),
                            n=n_b,
                            mean_conf=round(sum(c for c, _ in pts) / n_b, 6) if n_b else "NA",
                            emp_acc=round(sum(a for _, a in pts) / n_b, 6) if n_b else "NA",
                        )
                    )

        # 6. Scenario-level detailed table (including extra, opposite, bridge, cycle, partner)
        for k, g in group_by(trials, "layout", "length", "case", "truth_class"):
            n = len(g)
            out["scenarios"].append(
                dict(
                    **k,
                    n=n,
                    eligible=sum(r["eligible"] == "1" for r in g),
                    identifiable=sum(r["identifiable"] == "1" for r in g),
                    sp_whole_hits=sum(r["sumprod_hit"] for r in g),
                    s39_whole_hits=sum(r["s39_phase_hit"] for r in g),
                    s39_un_hits=sum(r["s39_unordered_hit"] for r in g),
                    sp_call_ok=sum(r["sp_call"] == k["truth_class"] for r in g),
                    sp_call_unres=sum(r["sp_call"] == "unresolved" for r in g),
                    sp_map_ok=sum(r["sp_map"] == k["truth_class"] for r in g),
                    vt_map_ok=sum(r["vt_map"] == k["truth_class"] for r in g),
                    fh_map_ok=sum(r["fh_map"] == k["truth_class"] for r in g),
                    sp_iou=mean_std([float(r["sp_iou"]) for r in g if r["sp_iou"] != "NA"])[0],
                    s39_iou=mean_std([float(r["s39_iou"]) for r in g if r["s39_iou"] != "NA"])[0],
                )
            )

    # 7. Stratified event separation & ordering curve
    if sep:
        for k, g in group_by(sep, "layout", "length", "b_kind", "target_delta_cm"):
            b_st = _loc_stats(g, "boundary")
            s_st = _loc_stats(g, "switch")
            n = len(g)
            comb_map = sum(r["sp_map"] == "combined" for r in g)
            comb_call = sum(r["sp_call"] == "combined" for r in g)
            unres = sum(r["sp_call"] == "unresolved" for r in g)
            bd_map = sum(r["sp_map"] == "genuine_boundary" for r in g)
            pe_map = sum(r["sp_map"] == "phase_error" for r in g)
            # Ordering accuracy on non-zero delta
            dcm = float(k["target_delta_cm"])
            ord_ok = 0
            if dcm < 0:
                ord_ok = sum(float(r["sp_p_sltb"]) > float(r["sp_p_sgtb"]) for r in g)
            elif dcm > 0:
                ord_ok = sum(float(r["sp_p_sgtb"]) > float(r["sp_p_sltb"]) for r in g)
            out["separation_summary"].append(
                dict(
                    **k,
                    n=n,
                    identifiable_n=sum(r["identifiable"] == "1" for r in g),
                    sp_comb_map=ratio(comb_map, n),
                    sp_comb_call=ratio(comb_call, n),
                    sp_unres=ratio(unres, n),
                    sp_bd_map=ratio(bd_map, n),
                    sp_pe_map=ratio(pe_map, n),
                    ord_acc=ratio(ord_ok, n) if abs(dcm) > 1e-9 else "NA",
                    b_sp_ok05=b_st["sp_ok05"],
                    b_vt_ok05=b_st["vt_ok05"],
                    b_fh_ok05=b_st["fh_ok05"],
                    b_s39_ok05=b_st["s39_ok05"],
                    b_sp_mae=b_st["sp_mae"],
                    s_sp_ok05=s_st["sp_ok05"],
                    s_vt_ok05=s_st["vt_ok05"],
                    s_fh_ok05=s_st["fh_ok05"],
                    s_sp_mae=s_st["sp_mae"],
                    sp_iou=b_st["sp_iou"],
                    s39_iou=b_st["s39_iou"],
                )
            )
        # Also aggregate by shared-side vs nonshared-side signed delta for drop_p & drop_last!
        for k, g in group_by(sep, "layout", "length", "b_kind"):
            # Bin by signed shared_delta_cm: <0 (switch in shared side), ==0 (coincident), >0 (switch in nonshared side)
            for reg_name, fn in (
                ("switch_in_shared", lambda r: float(r["shared_delta_cm"]) < -1e-6),
                ("coincident", lambda r: abs(float(r["shared_delta_cm"])) <= 1e-6),
                ("switch_in_nonshared", lambda r: float(r["shared_delta_cm"]) > 1e-6),
            ):
                sub = [r for r in g if r["shared_delta_cm"] != "NA" and fn(r)]
                if not sub:
                    continue
                b_st = _loc_stats(sub, "boundary")
                s_st = _loc_stats(sub, "switch")
                out["identifiability_regimes"].append(
                    dict(
                        **k,
                        regime=reg_name,
                        n=len(sub),
                        identifiable_n=sum(r["identifiable"] == "1" for r in sub),
                        sp_comb_map=ratio(sum(r["sp_map"] == "combined" for r in sub), len(sub)),
                        sp_comb_call=ratio(sum(r["sp_call"] == "combined" for r in sub), len(sub)),
                        sp_bd_map=ratio(sum(r["sp_map"] == "genuine_boundary" for r in sub), len(sub)),
                        sp_unres=ratio(sum(r["sp_call"] == "unresolved" for r in sub), len(sub)),
                        b_sp_ok05=b_st["sp_ok05"],
                        b_s39_ok05=b_st["s39_ok05"],
                        s_sp_ok05=s_st["sp_ok05"],
                    )
                )

    # 8. Stress & sensitivity summary
    if stress:
        mark_whole_hits(stress, cuts)
        for k, g in group_by(stress, "stress", "layout", "length"):
            cl = _classification_metrics([r for r in g if r["identifiable"] == "1"], "sp_call")
            cl_map = _classification_metrics([r for r in g if r["identifiable"] == "1"], "sp_map")
            wh_sp = _whole_rates(g, "sumprod")
            wh_39 = _whole_rates(g, "s39_phase")
            b_rows = [r for r in g if r["truth_class"] in ("genuine_boundary", "combined")]
            b_st = _loc_stats(b_rows, "boundary")
            out["stress_summary"].append(
                dict(
                    **k,
                    trials=len(g),
                    eligible_rate=ratio(sum(r["eligible"] == "1" for r in g), len(g)),
                    sp_recall=wh_sp["recall"],
                    sp_fdf=wh_sp["fdf"],
                    s39_recall=wh_39["recall"],
                    s39_fdf=wh_39["fdf"],
                    sp_call_acc_res=cl.get("acc_resolved", "NA"),
                    sp_call_res_rate=cl.get("resolved_rate", "NA"),
                    sp_map_f1=cl_map.get("macro_f1", "NA"),
                    b_sp_ok05=b_st.get("sp_ok05", "NA"),
                    b_s39_ok05=b_st.get("s39_ok05", "NA"),
                    sp_iou=b_st.get("sp_iou", "NA"),
                )
            )

    # 9. Multi-event FHMM comparison
    if multi:
        for k, g in group_by(multi, "multi_mode", "layout", "length"):
            n = len(g)
            out["multi_event_summary"].append(
                dict(
                    **k,
                    n=n,
                    sp_iou=mean_std([float(r["sp_iou"]) for r in g if r["sp_iou"] != "NA"])[0],
                    fh_iou=mean_std([float(r["fh_iou"]) for r in g if r["fh_iou"] != "NA"])[0],
                    s39_iou=mean_std([float(r["s39_iou"]) for r in g if r["s39_iou"] != "NA"])[0],
                    fh_mean_exp_b=mean_std([float(r["fh_exp_b"]) for r in g if r["fh_exp_b"] != "NA"])[0],
                    fh_mean_exp_s=mean_std([float(r["fh_exp_s"]) for r in g if r["fh_exp_s"] != "NA"])[0],
                    sp_phase_or_comb=ratio(sum(r["sp_map"] in ("phase_error", "combined") for r in g), n),
                    fh_phase_or_comb=ratio(sum(r["fh_map"] in ("phase_error", "combined") for r in g), n),
                    sp_bound_or_comb=ratio(sum(r["sp_map"] in ("genuine_boundary", "combined") for r in g), n),
                    fh_bound_or_comb=ratio(sum(r["fh_map"] in ("genuine_boundary", "combined") for r in g), n),
                )
            )

    # 10. Withheld-allele reconstruction
    if alleles:
        for k, g in group_by(alleles, "layout", "length", "truth_class", "view"):
            sites = sum(int(r["sites"]) for r in g)
            sp_ok = sum(int(r["sp_ok"]) for r in g)
            fh_ok = sum(int(r["fh_ok"]) for r in g)
            s39_n = sum(int(r["s39_n"]) for r in g)
            s39_ok = sum(int(r["s39_ok"]) for r in g)
            sp_conf = sum(int(r["sp_conf"]) for r in g)
            sp_conf_ok = sum(int(r["sp_conf_ok"]) for r in g)
            bl_conf = sum(int(r["blind_conf"]) for r in g)
            bl_conf_ok = sum(int(r["blind_conf_ok"]) for r in g)
            out["allele_reconstruction"].append(
                dict(
                    **k,
                    windows=len(g),
                    sites=sites,
                    sp_acc=ratio(sp_ok, sites),
                    fh_acc=ratio(fh_ok, sites),
                    s39_acc=ratio(s39_ok, s39_n),
                    sp_brier=ratio(math.fsum(float(r["sp_brier"]) for r in g), sites),
                    fh_brier=ratio(math.fsum(float(r["fh_brier"]) for r in g), sites),
                    sp_yield90=ratio(sp_conf, sites),
                    sp_acc90=ratio(sp_conf_ok, sp_conf),
                    blind_brier=ratio(math.fsum(float(r["blind_brier"]) for r in g), sites),
                    freq_brier=ratio(math.fsum(float(r["freq_brier"]) for r in g), sites),
                    blind_yield90=ratio(bl_conf, sites),
                    blind_acc90=ratio(bl_conf_ok, bl_conf),
                )
            )

    # 11. Empirical family summaries (grid, crossovers, controls, transmissions)
    if emp_grid:
        mark_whole_hits(emp_grid, cuts)
        for k, g in group_by(emp_grid, "source", "layout", "length", "condition", "truth"):
            n = len(g)
            c_map = Counter(r["sp_map"] for r in g)
            c_call = Counter(r["sp_call"] for r in g)
            out["emp_grid_summary"].append(
                dict(
                    **k,
                    windows=n,
                    eligible=sum(r["eligible"] == "1" for r in g),
                    sp_whole=sum(r["sumprod_hit"] for r in g),
                    s39_whole=sum(r["s39_phase_hit"] for r in g),
                    s39_un=sum(r["s39_unordered_hit"] for r in g),
                    map_cont=c_map["continuous"],
                    map_phase=c_map["phase_error"],
                    map_bound=c_map["genuine_boundary"],
                    map_comb=c_map["combined"],
                    map_bg=c_map["background_subgroup"],
                    call_unres=c_call["unresolved"],
                )
            )

    if emp_xo:
        for k, g in group_by(emp_xo, "source", "boundary_kind", "layout", "length", "condition", "truth_class"):
            n = len(g)
            sp_b_ok05 = s39_b_ok05 = sp_s_ok05 = sp_both_ok05 = 0
            b_errs = []
            for r in g:
                b_true = float(r["b_cm"])
                L = float(r["length"])
                b_hit = False
                if r["sp_b_map"] != "NA":
                    err = abs(float(r["sp_b_map"]) - b_true)
                    b_errs.append(err)
                    if r["sp_map"] in ("genuine_boundary", "combined") and r["sp_side"] == r["truth_side"] and err <= 0.5 + 1e-9:
                        sp_b_ok05 += 1
                        b_hit = True
                if r["s39_alt"] == r["truth_side"] and float(r["s39_pooled"]) < 0:
                    if abs(int(r["s39_altcut"]) * L / 8.0 - b_true) <= 0.5 + 1e-9:
                        s39_b_ok05 += 1
                s_hit = False
                if r["s_cm"] != "NA" and r["sp_s_map"] != "NA":
                    if r["sp_map"] in ("phase_error", "combined") and abs(float(r["sp_s_map"]) - float(r["s_cm"])) <= 0.5 + 1e-9:
                        sp_s_ok05 += 1
                        s_hit = True
                if b_hit and s_hit:
                    sp_both_ok05 += 1
            out["emp_crossover_summary"].append(
                dict(
                    **k,
                    n=n,
                    sp_map_ok=sum(r["sp_map"] == k["truth_class"] for r in g),
                    sp_call_ok=sum(r["sp_call"] == k["truth_class"] for r in g),
                    sp_call_unres=sum(r["sp_call"] == "unresolved" for r in g),
                    sp_map_bound=sum(r["sp_map"] == "genuine_boundary" for r in g),
                    sp_map_comb=sum(r["sp_map"] == "combined" for r in g),
                    sp_map_phase=sum(r["sp_map"] == "phase_error" for r in g),
                    sp_b_ok05=ratio(sp_b_ok05, n),
                    s39_b_ok05=ratio(s39_b_ok05, n),
                    sp_b_mae=mean_std(b_errs)[0],
                    sp_s_ok05=ratio(sp_s_ok05, n) if k["truth_class"] == "combined" else "NA",
                    sp_both_ok05=ratio(sp_both_ok05, n) if k["truth_class"] == "combined" else "NA",
                    sp_both_n=sp_both_ok05 if k["truth_class"] == "combined" else "NA",
                )
            )

    if emp_ctrl:
        mark_whole_hits(emp_ctrl, cuts)
        for k, g in group_by(emp_ctrl, "length", "diploid"):
            out["emp_control_summary"].append(
                dict(
                    **k,
                    windows=len(g),
                    eligible=sum(r["eligible"] == "1" for r in g),
                    sp_whole=sum(r["sumprod_hit"] for r in g),
                    vt_whole=sum(r["viterbi_hit"] for r in g),
                    fh_whole=sum(r["fhmm_hit"] for r in g),
                    s39_whole=sum(r["s39_phase_hit"] for r in g),
                    s39_un=sum(r["s39_unordered_hit"] for r in g),
                    sp_map_bg=sum(r["sp_map"] == "background_subgroup" for r in g),
                )
            )

    if emp_trans:
        for k, g in group_by(emp_trans, "source", "layout", "length", "condition", "view"):
            sites = sum(int(r["sites"]) for r in g)
            out["emp_transmission_summary"].append(
                dict(
                    **k,
                    windows=len(g),
                    sites=sites,
                    sp_acc=ratio(sum(int(r["sp_ok"]) for r in g), sites),
                    fh_acc=ratio(sum(int(r["fh_ok"]) for r in g), sites),
                    s39_acc=ratio(sum(int(r["s39_ok"]) for r in g), sum(int(r["s39_n"]) for r in g)),
                    sp_brier=ratio(math.fsum(float(r["sp_brier"]) for r in g), sites),
                    blind_brier=ratio(math.fsum(float(r["blind_brier"]) for r in g), sites),
                    freq_brier=ratio(math.fsum(float(r["freq_brier"]) for r in g), sites),
                )
            )

    # 11b. External ancIBD vs Study 40 nuclear crossover localization table
    if emp_anc and emp_xo and families:
        fam_to_sib = {
            r["family"]: tuple(r["partners"].split(","))
            for r in families
            if r["kind"] == "nuclear_2child"
        }
        anc_ends = defaultdict(list)
        for r in emp_anc:
            if r["condition"] == "natural" and r["rel"] == "sib" and r["start_cm"] != "NA":
                key = (r["id1"], r["id2"])
                for col in ("start_cm", "end_cm"):
                    v = float(r[col])
                    if 1.0 < v < 110.0:
                        anc_ends[key].append(v)
        for r in emp_xo:
            if (
                r["source"] == "1000G_nuclear_xo"
                and r["layout"] == "PDS"
                and r["length"] == "5"
                and r["condition"] == "natural"
            ):
                sib = fam_to_sib.get(r["family"])
                if not sib:
                    continue
                mid = 0.5 * (float(r["xo_lo_cm"]) + float(r["xo_hi_cm"]))
                sp_abs = float(r["w_lo_cm"]) + float(r["sp_b_map"])
                ends = anc_ends.get(sib, [])
                nearest = min(ends, key=lambda e: abs(e - mid)) if ends else float("nan")
                vis = (not math.isnan(nearest)) and abs(nearest - mid) < 3.0
                out["emp_ancibd_comparison"].append(
                    dict(
                        family=r["family"],
                        sib1=sib[0],
                        sib2=sib[1],
                        parent=r["parent"],
                        mend_mid_cm=round(mid, 4),
                        sp_cm=round(sp_abs, 4),
                        sp_err_cm=round(abs(sp_abs - mid), 4),
                        ancibd_visible=int(vis),
                        ancibd_cm=round(nearest, 4) if vis else "NA",
                        ancibd_err_cm=round(abs(nearest - mid), 4) if vis else "NA",
                        sp_vs_anc_cm=round(abs(sp_abs - nearest), 4) if vis else "NA",
                    )
                )

    # 12. Pre-registered decision criterion audit (primary layouts PDS, PSS, PDDS x 5, 10 cM)
    if trials:
        wh_idx = {(r["layout"], str(r["length"]), r["method"]): r for r in out["whole_interval"]}
        cl_idx = {
            (r["subset"], r["layout"], str(r["length"]), r["method"]): r
            for r in out["event_classification"]
        }
        uc_idx = {
            (r["layout"], str(r["length"]), r["variant"]): r
            for r in out["uncertainty_calibration"]
        }
        lb_idx = {
            (r["layout"], str(r["length"]), r["truth_class"], r["b_kind"], r["identifiable"]): r
            for r in out["localization_boundary"]
        }
        for layout in ("PDS", "PSS", "PDDS", "PPS"):
            for length in ("5", "10"):
                sp_w = wh_idx[(layout, length, "sumprod")]
                s39_w = wh_idx[(layout, length, "s39_phase")]
                cl_i = cl_idx[("identifiable", layout, length, "sumprod_call")]
                uc_i = uc_idx[(layout, length, "calibrated")]
                comb_d = lb_idx[(layout, length, "combined", "drop_last", "all")]

                fdf_ok = sp_w["fdf"] != "NA" and float(sp_w["fdf"]) <= 0.05
                rec_ok = float(sp_w["recall"]) >= float(s39_w["recall"]) - 0.02
                fp_cut_ok = (
                    int(sp_w["wrong_partial"]) * 2 <= int(s39_w["wrong_partial"])
                    if int(s39_w["wrong_partial"]) > 0
                    else int(sp_w["wrong_partial"]) == 0
                )
                crit1 = int(fdf_ok and rec_ok and fp_cut_ok)
                b_gain = float(comb_d["sp_ok05"]) - float(comb_d["s39_ok05"])
                crit2 = int(b_gain >= 0.15)
                crit3 = int(float(uc_i["ece"]) <= 0.05 and float(cl_i["acc_resolved"]) >= 0.85)
                out["decision"].append(
                    dict(
                        layout=layout,
                        length=length,
                        sp_recall=sp_w["recall"],
                        s39_recall=s39_w["recall"],
                        sp_fdf=sp_w["fdf"],
                        s39_fdf=s39_w["fdf"],
                        sp_fp_partial=sp_w["wrong_partial"],
                        s39_fp_partial=s39_w["wrong_partial"],
                        comb_drop_b_sp=comb_d["sp_ok05"],
                        comb_drop_b_s39=comb_d["s39_ok05"],
                        comb_drop_b_gain=round(b_gain, 6),
                        ece=uc_i["ece"],
                        acc_resolved=cl_i["acc_resolved"],
                        resolved_rate=cl_i["resolved_rate"],
                        crit1_whole=crit1,
                        crit2_loc=crit2,
                        crit3_cal=crit3,
                        pass_sim=int(crit1 and crit2 and crit3),
                    )
                )

    # 13. Historical Tàrrega compact summary across the 9 library x reference sensitivity checks
    if tarrega:
        for k, g in group_by(tarrega, "case", "span", "chrom", "layout"):
            c_map = Counter(r["sp_map"] for r in g)
            c_diag = Counter(r["sp_diagnostic_label"] for r in g)
            c_fh = Counter(r["fh_map"] for r in g)
            pos_both_sp = sum(
                float(r["sp_ts_full"]) > 0 and float(r["sp_tv_full"]) > 0 for r in g if r["eligible"] == "1"
            )
            pos_both_39 = sum(
                r["s39_weaker"] != "NA" and float(r["s39_weaker"]) > 0 for r in g if r["eligible"] == "1"
            )
            merged_eur = next(
                (r for r in g if r["library"] == "merged" and r["reference"] == "EUR"), g[0]
            )
            out["tarrega_summary"].append(
                dict(
                    **k,
                    length_cm=merged_eur["length_cm"],
                    ts=merged_eur["ts"],
                    tv=merged_eur["tv"],
                    checks=len(g),
                    sp_pos_both=pos_both_sp,
                    s39_pos_both=pos_both_39,
                    merged_eur_map=merged_eur["sp_map"],
                    merged_eur_diag=merged_eur["sp_diagnostic_label"],
                    merged_eur_p_cont=merged_eur["sp_p_cont"],
                    merged_eur_p_phase=merged_eur["sp_p_phase"],
                    merged_eur_p_bound=merged_eur["sp_p_bound"],
                    merged_eur_p_comb=merged_eur["sp_p_comb"],
                    merged_eur_p_bg=merged_eur["sp_p_bg"],
                    merged_eur_b_cm=merged_eur["sp_b_map_cm"],
                    merged_eur_b_ci=f"[{merged_eur['sp_b_lo_cm']},{merged_eur['sp_b_hi_cm']}]",
                    merged_eur_s_cm=merged_eur["sp_s_map_cm"],
                    merged_eur_s_ci=f"[{merged_eur['sp_s_lo_cm']},{merged_eur['sp_s_hi_cm']}]",
                    map_counts=",".join(f"{h}:{c_map[h]}" for h in HYPOTHESES if c_map[h]),
                    diag_counts=",".join(f"{h}:{c_diag[h]}" for h in CLASSES if c_diag[h]),
                    fh_counts=",".join(f"{h}:{c_fh[h]}" for h in HYPOTHESES if c_fh[h]),
                )
            )

    for name, rows in out.items():
        write_tsv(folder, name, rows)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path, nargs="?", default=ROOT / "outputs")
    res = build_all(ap.parse_args().out)
    for name, rows in sorted(res.items()):
        print(f"wrote {name}.tsv ({len(rows)} rows)")
