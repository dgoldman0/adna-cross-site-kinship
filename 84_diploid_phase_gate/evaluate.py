"""Evaluate Study 84 Module 1 (ground-truth GLIMPSE2 fidelity & regional lift) and Module 2 (real ancient pileups)."""

import argparse
import json
from pathlib import Path

import numpy as np
from common import (
    BANDS,
    BASE_ERR,
    CHROMS,
    DIST_EDGES,
    M1_ARMS,
    M1_COMM_SIZE,
    M1_DEPTHS,
    M1_N,
    M1_PANELS,
    M1_REGIONS,
    M2_ARMS,
    M2_DEPTHS,
    M2_PANELS,
    OUT,
    SEED,
    W,
    arm_tag,
    read_tsv,
    save_tsv,
)
from scipy.optimize import least_squares


def pair_indices(cm, lo, hi):
    order = np.argsort(cm)
    pos = cm[order]
    aa = np.searchsorted(pos, pos + lo)
    bb = np.searchsorted(pos, pos + hi, side="right")
    counts = bb - aa
    if counts.sum() == 0:
        return np.empty(0, dtype=np.int32), np.empty(0, dtype=np.int32)
    l = order[np.repeat(np.arange(len(cm), dtype=np.int32), counts)]
    r = order[np.concatenate([np.arange(a, b, dtype=np.int32) for a, b in zip(aa, bb) if b > a])]
    return l, r


def compute_moments(dose, orient, l, r):
    """Unbiased within-community covariance (unphased & phased). dose/orient: (n_comm, n_p, n_s)."""
    n_comm, n_p, _ = dose.shape
    m = len(l)
    unph = np.empty((n_comm, m), dtype=np.float64)
    ph = np.empty((n_comm, m), dtype=np.float64)
    scale = n_p / (n_p - 1.0)
    for i in range(0, m, 2000):
        s = slice(i, i + 2000)
        x = dose[:, :, l[s]]
        y = dose[:, :, r[s]]
        ox = orient[:, :, l[s]]
        oy = orient[:, :, r[s]]
        u = ((x * y).mean(1) - x.mean(1) * y.mean(1)) * scale
        unph[:, s] = u
        ph[:, s] = u + (ox * oy).mean(1) / 4.0
    return unph, ph


def fit_switch_curve(d_mid, c_obs, weights):
    """Fit c(d) = 0.5 + 0.5 * (1 - 2*eps)^2 * exp(-2 * rho * d) via weighted least squares."""
    mask = (weights > 0) & np.isfinite(c_obs) & np.isfinite(d_mid)
    if mask.sum() < 2:
        return 0.5, 0.0, float("nan")
    d = np.asarray(d_mid[mask], dtype=np.float64)
    y = np.asarray(c_obs[mask], dtype=np.float64)
    sw = np.sqrt(np.asarray(weights[mask], dtype=np.float64))

    def resid(params):
        eps, rho = params
        pred = 0.5 + 0.5 * ((1.0 - 2.0 * eps) ** 2) * np.exp(-2.0 * rho * d)
        return sw * (pred - y)

    res = least_squares(resid, x0=[0.05, 0.5], bounds=([0.0, 0.0], [0.499, 25.0]))
    eps_hat, rho_hat = float(res.x[0]), float(res.x[1])
    pred = 0.5 + 0.5 * ((1.0 - 2.0 * eps_hat) ** 2) * np.exp(-2.0 * rho_hat * d)
    rmse = float(np.sqrt(np.average((pred - y) ** 2, weights=weights[mask])))
    return eps_hat, rho_hat, rmse


def hap4_windows(cm, min_span=0.06, max_span=0.44):
    """Greedy non-overlapping 4-SNP windows whose span falls in [min_span, max_span] cM."""
    n = len(cm)
    wins = []
    i = 0
    while i + 3 < n:
        # Pick 4 consecutive sites if span in range, else slide right
        span = cm[i + 3] - cm[i]
        if min_span <= span <= max_span:
            wins.append((i, i + 1, i + 2, i + 3))
            i += 4
        elif span < min_span:
            # Find first j > i+3 with span >= min_span and take 4 spaced indices inside [i, j]
            j = int(np.searchsorted(cm, cm[i] + min_span))
            if j < n and (cm[j] - cm[i]) <= max_span and j - i >= 3:
                mid1 = i + (j - i) // 3
                mid2 = i + (2 * (j - i)) // 3
                if len({i, mid1, mid2, j}) == 4:
                    wins.append((i, mid1, mid2, j))
                    i = j + 1
                    continue
            i += 1
        else:
            i += 1
    return np.array(wins, dtype=np.int32) if wins else np.empty((0, 4), dtype=np.int32)


def score_hap4_communities(gt_comm, wins):
    """Compute exact 16-state phased haplotype freqs & marginal-subtracted residuals per community.
    gt_comm: (n_comm, n_p, 2, n_s) int8 in {0, 1}. Returns (f_full, f_resid) of shape (n_comm, n_win * 16).
    """
    n_comm, n_p, _, _ = gt_comm.shape
    n_w = len(wins)
    if n_w == 0:
        return np.zeros((n_comm, 0)), np.zeros((n_comm, 0))
    haps = gt_comm.reshape(n_comm, 2 * n_p, -1)  # (n_comm, 16, n_s)
    f_full = np.empty((n_comm, n_w, 16), dtype=np.float64)
    f_res = np.empty((n_comm, n_w, 16), dtype=np.float64)
    bits = np.array([[((s >> b) & 1) for b in (3, 2, 1, 0)] for s in range(16)], dtype=np.int8)
    for wi, idx4 in enumerate(wins):
        sub = haps[:, :, idx4]  # (n_comm, 2*n_p, 4)
        codes = (sub[:, :, 0] << 3) | (sub[:, :, 1] << 2) | (sub[:, :, 2] << 1) | sub[:, :, 3]
        p1 = sub.mean(1)  # (n_comm, 4)
        for ci in range(n_comm):
            cnt = np.bincount(codes[ci], minlength=16) / (2.0 * n_p)
            f_full[ci, wi] = cnt
            # Independent product for all 16 states
            p = p1[ci]
            indep = np.prod(np.where(bits == 1, p[None, :], 1.0 - p[None, :]), axis=1)
            f_res[ci, wi] = cnt - indep
    return f_full.reshape(n_comm, -1), f_res.reshape(n_comm, -1)


def period_centered_affinity(mat):
    """mat: (16, M) with rows 0..7 early, 8..15 late -> (8, 8) mean dot product."""
    if mat.shape[1] == 0:
        return np.zeros((M1_REGIONS, M1_REGIONS))
    e = mat[:M1_REGIONS] - mat[:M1_REGIONS].mean(0, keepdims=True)
    l = mat[M1_REGIONS:] - mat[M1_REGIONS:].mean(0, keepdims=True)
    return (e @ l.T) / mat.shape[1]


def rank_metrics(score_mat, truth_ref_mat=None):
    """Evaluate 8x8 early-vs-late affinity matrix on ground-truth regional identity."""
    n = M1_REGIONS
    top1 = 0.0
    tvr = 0.0
    sis = 0.0
    for i in range(n):
        row = score_mat[i]
        mx = row.max()
        if row[i] == mx:
            top1 += 1.0 / float((row == mx).sum())
        for j in range(n):
            if j == i:
                continue
            tvr += 1.0 if row[i] > row[j] else (0.5 if row[i] == row[j] else 0.0)
        js = i ^ 1
        sis += 1.0 if row[i] > row[js] else (0.5 if row[i] == row[js] else 0.0)

    agree224 = float("nan")
    if truth_ref_mat is not None:
        ag = 0.0
        for i in range(n):
            for j in range(n):
                for k in range(j + 1, n):
                    dt = truth_ref_mat[i, j] - truth_ref_mat[i, k]
                    ds = score_mat[i, j] - score_mat[i, k]
                    if dt == 0:
                        ag += 0.5
                    elif ds == 0:
                        ag += 0.5
                    elif (dt > 0) == (ds > 0):
                        ag += 1.0
        agree224 = ag
    return top1, tvr, sis, agree224


def loo_ridge_combine(s1, s2, lam=1.0):
    """Leave-one-early-region-out standardized ridge combination predicting true match I(i==j)."""
    n = M1_REGIONS
    y = np.eye(n)
    pred = np.zeros((n, n))
    for i in range(n):
        tr = [r for r in range(n) if r != i]
        x1 = s1[tr].ravel()
        x2 = s2[tr].ravel()
        yt = y[tr].ravel()
        m1, sd1 = x1.mean(), max(x1.std(), 1e-12)
        m2, sd2 = x2.mean(), max(x2.std(), 1e-12)
        X = np.column_stack([np.ones(len(x1)), (x1 - m1) / sd1, (x2 - m2) / sd2])
        pen = np.diag([0.0, lam, lam])
        beta = np.linalg.solve(X.T @ X + pen, X.T @ yt)
        Xt = np.column_stack([np.ones(n), (s1[i] - m1) / sd1, (s2[i] - m2) / sd2])
        pred[i] = Xt @ beta
    return pred


def zsum_combine(s1, s2):
    """Zero-fit equal-variance standardized sum (centered within each row)."""
    def norm(m):
        c = m - m.mean(1, keepdims=True)
        return c / max(c.std(), 1e-12)
    return norm(s1) + norm(s2)


def count_reversals(m1, m2):
    n = M1_REGIONS
    rev56 = 0
    rev224 = 0
    for i in range(n):
        for j in range(n):
            if j != i:
                d1 = m1[i, i] - m1[i, j]
                d2 = m2[i, i] - m2[i, j]
                if d1 * d2 < 0:
                    rev56 += 1
            for k in range(j + 1, n):
                d1 = m1[i, j] - m1[i, k]
                d2 = m2[i, j] - m2[i, k]
                if d1 * d2 < 0:
                    rev224 += 1
    return rev56, rev224


def apply_geno_switch_perturbation(gt_true, cm, conf_3x3, eps_pt, rho_sw, rng):
    """Apply measured (C_3x3, eps_pt, rho_sw) operator to true phased haplotypes (N, 2, S)."""
    n_ind, _, n_s = gt_true.shape
    g_true = gt_true[:, 0, :] + gt_true[:, 1, :]  # (N, S) in {0, 1, 2}
    u = rng.random((n_ind, n_s))
    cdf = np.cumsum(conf_3x3, axis=1)
    # Sample g_hat per entry
    g_hat = np.empty_like(g_true)
    for g0 in (0, 1, 2):
        mask = g_true == g0
        ug = u[mask]
        g_hat[mask] = (ug >= cdf[g0, 0]).astype(np.int8) + (ug >= cdf[g0, 1]).astype(np.int8)

    out = np.zeros_like(gt_true)
    out[:, 0, :][g_hat == 2] = 1
    out[:, 1, :][g_hat == 2] = 1
    # True hets retained as hets keep original phase before switch process
    keep_het = (g_hat == 1) & (g_true == 1)
    out[:, 0, :][keep_het] = gt_true[:, 0, :][keep_het]
    out[:, 1, :][keep_het] = gt_true[:, 1, :][keep_het]
    # False-positive hets get random phase
    fp_het = (g_hat == 1) & (g_true != 1)
    rbit = rng.integers(2, size=int(fp_het.sum()), dtype=np.int8)
    out[:, 0, :][fp_het] = rbit
    out[:, 1, :][fp_het] = 1 - rbit

    # Continuous-time two-state Markov block switch along chromosome + point flip
    d_cm = np.diff(cm)
    p_sw = 0.5 * (1.0 - np.exp(-2.0 * rho_sw * np.maximum(d_cm, 0.0)))
    steps = (rng.random((n_ind, n_s - 1)) < p_sw[None, :]).astype(np.int8)
    parity = np.zeros((n_ind, n_s), dtype=np.int8)
    parity[:, 1:] = np.cumsum(steps, axis=1) & 1
    pt = (rng.random((n_ind, n_s)) < eps_pt).astype(np.int8)
    flip = (parity ^ pt).astype(bool)
    a0 = np.where(flip, out[:, 1, :], out[:, 0, :])
    a1 = np.where(flip, out[:, 0, :], out[:, 1, :])
    out[:, 0, :] = a0
    out[:, 1, :] = a1
    return out


def eval_module1(chroms, imp_root, out_dir):
    imp_root = Path(imp_root)
    # Accumulators across chromosomes
    arm_keys = [(d, p, sh) for d, p, sh in M1_ARMS]

    # Per-arm accumulators
    geno_acc = {}
    phase_acc = {}
    bin_acc = {}
    for key in arm_keys:
        for band in ("common", "rare"):
            geno_acc[(key, band)] = {
                "n": 0, "gp99": 0, "conc": 0, "het_tp": 0, "het_true": 0, "het_pred": 0,
                "sum_x": 0.0, "sum_y": 0.0, "sum_xx": 0.0, "sum_yy": 0.0, "sum_xy": 0.0,
                "conf": np.zeros((3, 3), dtype=np.int64),
            }
        phase_acc[key] = {
            "adj_sw": 0, "adj_pairs": 0, "adj_cm": 0.0,
            "short_c_ok": 0, "short_c_n": 0, "short_u_sum": 0.0, "short_u_n": 0,
            "short_ox": 0.0, "short_oy": 0.0, "short_oxx": 0.0, "short_oyy": 0.0, "short_oxy": 0.0, "short_on": 0,
            "long_c_ok": 0, "long_c_n": 0, "long_u_sum": 0.0, "long_u_n": 0,
        }
        bin_acc[key] = {
            "ok": np.zeros(len(DIST_EDGES) - 1, dtype=np.int64),
            "n": np.zeros(len(DIST_EDGES) - 1, dtype=np.int64),
            "dsum": np.zeros(len(DIST_EDGES) - 1, dtype=np.float64),
        }

    # Between-panel (include vs omit) phase stability per depth
    panel_phase = {d: {"ok": 0, "n": 0, "ox": 0.0, "oy": 0.0, "oxx": 0.0, "oyy": 0.0, "oxy": 0.0, "on": 0} for d in M1_DEPTHS}

    # Collect per-chrom community matrices for D_st, freq, and hap4
    d_true_list = []
    d_ref_list = {"include": [], "omit": []}
    d_imp_list = {key: [] for key in arm_keys}
    d_unph_list = {key: [] for key in arm_keys}
    f_true_common, f_true_all = [], []
    f_imp_common = {key: [] for key in arm_keys}
    f_imp_all = {key: [] for key in arm_keys}
    h4_true_full, h4_true_res = [], []
    h4_imp_full = {key: [] for key in arm_keys}
    h4_imp_res = {key: [] for key in arm_keys}

    # Store per-chrom true common TV data for calibrating Track B extra shrinkage
    chr_true_common = {}

    for c in chroms:
        folder = W / f"chr{c}"
        with np.load(folder / "grid.npz") as g, np.load(folder / "m1_data.npz") as md:
            tv_idx = g["tv_idx"]
            cm_tv = g["cm"][tv_idx]
            freq_tv = g["freq"][tv_idx]
            maf_tv = np.minimum(freq_tv, 1.0 - freq_tv)
            gt_true_tv = md["gt_true"][:, :, tv_idx]  # (128, 2, n_tv)
            ref_inc = g["ref_g_m1_inc"]  # (n_tv, 800, 2)
            ref_om = g["ref_g_omit"]

        common_local = np.flatnonzero(maf_tv >= 0.05)
        rare_local = np.flatnonzero((maf_tv >= 0.005) & (maf_tv < 0.05))
        all_local = np.flatnonzero(maf_tv >= 0.005)

        cm_c = cm_tv[common_local]
        sl, sr = pair_indices(cm_c, *BANDS["short"])
        ll, lr = pair_indices(cm_c, *BANDS["long"])
        bl, br = pair_indices(cm_c, float(DIST_EDGES[0]), float(DIST_EDGES[-1]))
        b_dist = cm_c[br] - cm_c[bl]
        b_idx = np.clip(np.searchsorted(DIST_EDGES, b_dist, side="right") - 1, 0, len(DIST_EDGES) - 2)

        wins = hap4_windows(cm_c, *BANDS["short"])

        # True phased quantities on common TVs
        gt_t_c = gt_true_tv[:, :, common_local]  # (128, 2, n_c)
        g_t_c = gt_t_c[:, 0, :] + gt_t_c[:, 1, :]
        o_t_c = (gt_t_c[:, 0, :] - gt_t_c[:, 1, :]).astype(np.float64)
        chr_true_common[c] = (gt_t_c, cm_c, sl, sr)

        dose_t_c = (g_t_c / 2.0).reshape(2 * M1_REGIONS, M1_COMM_SIZE, -1)
        orient_t_c = o_t_c.reshape(2 * M1_REGIONS, M1_COMM_SIZE, -1)
        _, d_t_ph = compute_moments(dose_t_c, orient_t_c, sl, sr)
        d_true_list.append(d_t_ph)

        # Reference panel D_ref on short common pairs
        for pname, rgt in [("include", ref_inc), ("omit", ref_om)]:
            H = rgt[common_local].transpose(1, 2, 0).reshape(-1, len(common_local)).astype(np.float64)
            mu_h = H.mean(0)
            dref = np.empty(len(sl), dtype=np.float64)
            for i in range(0, len(sl), 2000):
                s = slice(i, i + 2000)
                dref[s] = (H[:, sl[s]] * H[:, sr[s]]).mean(0) - mu_h[sl[s]] * mu_h[sr[s]]
            d_ref_list[pname].append(dref)

        # True frequencies & hap4
        end_c = np.unique(np.r_[sl, sr])
        f_true_common.append(dose_t_c[:, :, end_c].mean(1))
        gt_t_all = gt_true_tv[:, :, all_local]
        f_true_all.append(((gt_t_all[:, 0, :] + gt_t_all[:, 1, :]) / 2.0).reshape(2 * M1_REGIONS, M1_COMM_SIZE, -1).mean(1))
        hf, hr = score_hap4_communities(gt_t_c.reshape(2 * M1_REGIONS, M1_COMM_SIZE, 2, -1), wins)
        h4_true_full.append(hf)
        h4_true_res.append(hr)

        # Load imputed arms for this chromosome
        cache_panel_c = {}
        for key in arm_keys:
            d, p, sh = key
            tag = arm_tag(d, p, sh)
            gt_i = np.empty((M1_N, 2, len(tv_idx)), dtype=np.int8)
            gp_i = np.empty((M1_N, len(tv_idx), 3), dtype=np.float32)
            for idx in range(M1_N):
                with np.load(imp_root / f"chr{c}" / "m1" / f"{tag}_{idx}.npz") as z:
                    gt_i[idx] = z["gt"][tv_idx].T
                    gp_i[idx] = z["gp"][tv_idx]
            gp_i /= np.maximum(gp_i.sum(2, keepdims=True), 1e-12)

            # Genotype accuracy on common & rare bands
            for band, loc in [("common", common_local), ("rare", rare_local)]:
                if len(loc) == 0:
                    continue
                acc = geno_acc[(key, band)]
                gt_sub = gt_true_tv[:, :, loc]
                g_tr = (gt_sub[:, 0, :] + gt_sub[:, 1, :]).ravel()
                gp_sub = gp_i[:, loc, :].reshape(-1, 3)
                g_pr = np.argmax(gp_sub, axis=1)
                d_pr = gp_sub[:, 1] + 2.0 * gp_sub[:, 2]
                acc["n"] += len(g_tr)
                acc["gp99"] += int((gp_sub.max(1) >= 0.99).sum())
                acc["conc"] += int((g_pr == g_tr).sum())
                acc["het_tp"] += int(((g_tr == 1) & (g_pr == 1)).sum())
                acc["het_true"] += int((g_tr == 1).sum())
                acc["het_pred"] += int((g_pr == 1).sum())
                x = g_tr.astype(np.float64)
                y = d_pr.astype(np.float64)
                acc["sum_x"] += float(x.sum())
                acc["sum_y"] += float(y.sum())
                acc["sum_xx"] += float((x * x).sum())
                acc["sum_yy"] += float((y * y).sum())
                acc["sum_xy"] += float((x * y).sum())
                np.add.at(acc["conf"], (g_tr, g_pr), 1)

            # Common TV phase & moments
            gt_c = gt_i[:, :, common_local]
            gp_c = gp_i[:, common_local, :].astype(np.float64)
            g_pr_c = np.argmax(gp_c, axis=2)
            o_pr_c = (gt_c[:, 0, :] - gt_c[:, 1, :]).astype(np.int8)
            h_pr_c = gp_c[:, :, 1] * o_pr_c
            dose_pr_c = (gp_c[:, :, 1] / 2.0 + gp_c[:, :, 2]).reshape(2 * M1_REGIONS, M1_COMM_SIZE, -1)
            orient_pr_c = h_pr_c.reshape(2 * M1_REGIONS, M1_COMM_SIZE, -1)

            if not sh:
                cache_panel_c[(d, p)] = (g_pr_c, o_pr_c, h_pr_c)

            # Adjacent-het SER
            pa = phase_acc[key]
            both_het = (g_t_c == 1) & (g_pr_c == 1)
            for ind in range(M1_N):
                pos_idx = np.flatnonzero(both_het[ind])
                if len(pos_idx) >= 2:
                    t_sign = o_t_c[ind, pos_idx]
                    p_sign = o_pr_c[ind, pos_idx]
                    sw = ((t_sign[:-1] * t_sign[1:]) != (p_sign[:-1] * p_sign[1:])).sum()
                    pa["adj_sw"] += int(sw)
                    pa["adj_pairs"] += len(pos_idx) - 1
                    pa["adj_cm"] += float(cm_c[pos_idx[-1]] - cm_c[pos_idx[0]])

            # Doubly-het pair concordance on short & long bands
            for bname, pl_idx, pr_idx in [("short", sl, sr), ("long", ll, lr)]:
                for st in range(0, len(pl_idx), 3000):
                    s = slice(st, st + 3000)
                    il, ir = pl_idx[s], pr_idx[s]
                    t_dh = (g_t_c[:, il] == 1) & (g_t_c[:, ir] == 1)
                    p_dh = t_dh & (g_pr_c[:, il] == 1) & (g_pr_c[:, ir] == 1)
                    match = (o_t_c[:, il] * o_t_c[:, ir]) == (o_pr_c[:, il] * o_pr_c[:, ir])
                    n_c = int(p_dh.sum())
                    ok_c = int((p_dh & match).sum())
                    n_u = int(t_dh.sum())
                    pa[f"{bname}_c_ok"] += ok_c
                    pa[f"{bname}_c_n"] += n_c
                    pa[f"{bname}_u_sum"] += ok_c + 0.5 * (n_u - n_c)
                    pa[f"{bname}_u_n"] += n_u
                    if bname == "short":
                        xt = (o_t_c[:, il] * o_t_c[:, ir]).ravel()
                        yp = (h_pr_c[:, il] * h_pr_c[:, ir]).ravel()
                        pa["short_ox"] += float(xt.sum())
                        pa["short_oy"] += float(yp.sum())
                        pa["short_oxx"] += float((xt * xt).sum())
                        pa["short_oyy"] += float((yp * yp).sum())
                        pa["short_oxy"] += float((xt * yp).sum())
                        pa["short_on"] += len(xt)

            # Fine distance bins (0.01 - 2.50 cM) for switch-curve fitting
            ba = bin_acc[key]
            for st in range(0, len(bl), 4000):
                s = slice(st, st + 4000)
                il, ir, bi, bd = bl[s], br[s], b_idx[s], b_dist[s]
                p_dh = (g_t_c[:, il] == 1) & (g_t_c[:, ir] == 1) & (g_pr_c[:, il] == 1) & (g_pr_c[:, ir] == 1)
                match = (o_t_c[:, il] * o_t_c[:, ir]) == (o_pr_c[:, il] * o_pr_c[:, ir])
                cnt_p = p_dh.sum(0)
                ok_p = (p_dh & match).sum(0)
                np.add.at(ba["n"], bi, cnt_p)
                np.add.at(ba["ok"], bi, ok_p)
                np.add.at(ba["dsum"], bi, cnt_p * bd)

            # Moments, frequencies, hap4
            u_m, p_m = compute_moments(dose_pr_c, orient_pr_c, sl, sr)
            d_unph_list[key].append(u_m)
            d_imp_list[key].append(p_m)
            f_imp_common[key].append(dose_pr_c[:, :, end_c].mean(1))
            gp_all = gp_i[:, all_local, :].astype(np.float64)
            d_all = (gp_all[:, :, 1] / 2.0 + gp_all[:, :, 2]).reshape(2 * M1_REGIONS, M1_COMM_SIZE, -1)
            f_imp_all[key].append(d_all.mean(1))
            hf_i, hr_i = score_hap4_communities(gt_c.reshape(2 * M1_REGIONS, M1_COMM_SIZE, 2, -1), wins)
            h4_imp_full[key].append(hf_i)
            h4_imp_res[key].append(hr_i)

        # Between-panel (include vs omit) phase concordance on short pairs
        for d in M1_DEPTHS:
            gi, oi, hi = cache_panel_c[(d, "include")]
            go, oo, ho = cache_panel_c[(d, "omit")]
            pp = panel_phase[d]
            for st in range(0, len(sl), 3000):
                s = slice(st, st + 3000)
                il, ir = sl[s], sr[s]
                dh = (gi[:, il] == 1) & (gi[:, ir] == 1) & (go[:, il] == 1) & (go[:, ir] == 1)
                ag = (oi[:, il] * oi[:, ir]) == (oo[:, il] * oo[:, ir])
                pp["ok"] += int((dh & ag).sum())
                pp["n"] += int(dh.sum())
                xi = (hi[:, il] * hi[:, ir]).ravel()
                yo = (ho[:, il] * ho[:, ir]).ravel()
                pp["ox"] += float(xi.sum())
                pp["oy"] += float(yo.sum())
                pp["oxx"] += float((xi * xi).sum())
                pp["oyy"] += float((yo * yo).sum())
                pp["oxy"] += float((xi * yo).sum())
                pp["on"] += len(xi)

    # --- Summarize genotype accuracy ---
    def corr_from_sums(sx, sy, sxx, syy, sxy, n):
        if n < 2:
            return float("nan")
        vx = sxx - sx * sx / n
        vy = syy - sy * sy / n
        if vx <= 0 or vy <= 0:
            return float("nan")
        return float((sxy - sx * sy / n) / np.sqrt(vx * vy))

    geno_rows = []
    for key in arm_keys:
        d, p, sh = key
        for band in ("common", "rare"):
            a = geno_acc[(key, band)]
            r = corr_from_sums(a["sum_x"], a["sum_y"], a["sum_xx"], a["sum_yy"], a["sum_xy"], a["n"])
            geno_rows.append((
                d, p, int(sh), band, a["n"],
                round(a["gp99"] / max(1, a["n"]), 6),
                round(a["conc"] / max(1, a["n"]), 6),
                round(r * r, 6) if np.isfinite(r) else "NA",
                round(a["het_tp"] / max(1, a["het_true"]), 6),
                round(a["het_tp"] / max(1, a["het_pred"]), 6),
            ))
    save_tsv("m1_genotype", "depth panel shuffled band n gp99 geno_conc dosage_r2 het_recall het_prec", geno_rows, out_dir)

    # --- Summarize phase fidelity, switch curve, and D_st shrinkage ---
    D_true = np.hstack(d_true_list)  # (16, n_pairs)
    D_ref = {p: np.concatenate(d_ref_list[p]) for p in M1_PANELS}

    def period_center(M):
        out = M.copy()
        out[:M1_REGIONS] -= out[:M1_REGIONS].mean(0, keepdims=True)
        out[M1_REGIONS:] -= out[M1_REGIONS:].mean(0, keepdims=True)
        return out

    D_true_c = period_center(D_true)
    sd_true_c = float(D_true_c.std())

    phase_rows = []
    bin_rows = []
    dst_rows = []
    error_model = {}

    for key in arm_keys:
        d, p, sh = key
        pa = phase_acc[key]
        ba = bin_acc[key]
        d_mid = ba["dsum"] / np.maximum(1, ba["n"])
        c_obs = ba["ok"] / np.maximum(1, ba["n"])
        eps_hat, rho_hat, rmse = fit_switch_curve(d_mid, c_obs, ba["n"])
        for bi in range(len(DIST_EDGES) - 1):
            bin_rows.append((
                d, p, int(sh),
                float(DIST_EDGES[bi]), float(DIST_EDGES[bi + 1]),
                round(float(d_mid[bi]), 5) if ba["n"][bi] else "NA",
                int(ba["n"][bi]), int(ba["ok"][bi]),
                round(float(c_obs[bi]), 6) if ba["n"][bi] else "NA",
            ))

        orient_r = corr_from_sums(pa["short_ox"], pa["short_oy"], pa["short_oxx"], pa["short_oyy"], pa["short_oxy"], pa["short_on"])
        phase_rows.append((
            d, p, int(sh),
            pa["adj_pairs"],
            round(pa["adj_sw"] / max(1, pa["adj_pairs"]), 6),
            round(pa["adj_sw"] / max(1e-9, pa["adj_cm"]), 6),
            pa["short_c_n"], round(pa["short_c_ok"] / max(1, pa["short_c_n"]), 6),
            pa["short_u_n"], round(pa["short_u_sum"] / max(1, pa["short_u_n"]), 6),
            round(orient_r, 6) if np.isfinite(orient_r) else "NA",
            pa["long_c_n"], round(pa["long_c_ok"] / max(1, pa["long_c_n"]), 6),
            round(eps_hat, 6), round(rho_hat, 6), round(rmse, 6),
        ))

        # D_st fidelity & donor-LD shrinkage
        D_imp = np.hstack(d_imp_list[key])
        D_imp_c = period_center(D_imp)
        r_cent = float(np.corrcoef(D_true_c.ravel(), D_imp_c.ravel())[0, 1])
        # Slope of centered D_imp on centered D_true
        slope_cent = float((D_true_c * D_imp_c).sum() / max((D_true_c ** 2).sum(), 1e-12))
        resid_cent = D_imp_c - slope_cent * D_true_c
        sd_resid_cent = float(resid_cent.std())

        # Regression of (D_imp - D_ref) on (D_true - D_ref)
        x_dev = (D_true - D_ref[p][None, :]).ravel()
        y_dev = (D_imp - D_ref[p][None, :]).ravel()
        x_dm = x_dev - x_dev.mean()
        y_dm = y_dev - y_dev.mean()
        beta_sig = float((x_dm * y_dm).sum() / max((x_dm * x_dm).sum(), 1e-12))
        alpha_int = float(y_dev.mean() - beta_sig * x_dev.mean())
        sd_dev_resid = float(np.std(y_dev - (alpha_int + beta_sig * x_dev)))

        # Unphased D_st correlation
        D_unph_c = period_center(np.hstack(d_unph_list[key]))
        r_unph = float(np.corrcoef(D_true_c.ravel(), D_unph_c.ravel())[0, 1])

        # Calibrate Track A (geno_switch) baseline on chr19-22 true genomes to isolate EXTRA donor shrinkage
        conf = geno_acc[(key, "common")]["conf"].astype(np.float64)
        conf_norm = conf / np.maximum(1.0, conf.sum(1, keepdims=True))
        if not sh:
            gs_slopes, gs_rs, gs_res_vars = [], [], []
            for rep in range(4):
                rng_cal = np.random.default_rng([SEED, 70, rep, M1_DEPTHS.index(d), M1_PANELS.index(p)])
                d_gs_parts = []
                for c in chroms:
                    gt_t_c, cm_c, sl, sr = chr_true_common[c]
                    gt_p = apply_geno_switch_perturbation(gt_t_c, cm_c, conf_norm, eps_hat, rho_hat, rng_cal)
                    dos_p = ((gt_p[:, 0, :] + gt_p[:, 1, :]) / 2.0).reshape(2 * M1_REGIONS, M1_COMM_SIZE, -1)
                    ori_p = (gt_p[:, 0, :] - gt_p[:, 1, :]).astype(np.float64).reshape(2 * M1_REGIONS, M1_COMM_SIZE, -1)
                    _, d_p = compute_moments(dos_p, ori_p, sl, sr)
                    d_gs_parts.append(d_p)
                D_gs_c = period_center(np.hstack(d_gs_parts))
                sl_g = float((D_true_c * D_gs_c).sum() / max((D_true_c ** 2).sum(), 1e-12))
                r_g = float(np.corrcoef(D_true_c.ravel(), D_gs_c.ravel())[0, 1])
                rv_g = float(np.var(D_gs_c - sl_g * D_true_c))
                gs_slopes.append(sl_g)
                gs_rs.append(r_g)
                gs_res_vars.append(rv_g)
            slope_gs = float(np.mean(gs_slopes))
            r_gs = float(np.mean(gs_rs))
            var_gs = float(np.mean(gs_res_vars))
            gamma_extra = float(np.clip(slope_cent / max(slope_gs, 1e-6), 0.0, 1.0))
            sigma_extra = float(np.sqrt(max(0.0, (sd_resid_cent ** 2) - (gamma_extra ** 2) * var_gs)))
            error_model[f"{d}_{p}"] = {
                "depth": d,
                "panel": p,
                "conf_3x3": conf_norm.tolist(),
                "eps_pt": eps_hat,
                "rho_sw": rho_hat,
                "r_glimpse": r_cent,
                "slope_glimpse": slope_cent,
                "beta_signal": beta_sig,
                "r_gs": r_gs,
                "slope_gs": slope_gs,
                "gamma_extra": gamma_extra,
                "sigma_extra": sigma_extra,
                "sd_true_c": sd_true_c,
            }
        else:
            slope_gs = r_gs = gamma_extra = sigma_extra = float("nan")

        dst_rows.append((
            d, p, int(sh), D_true.shape[1],
            round(r_cent, 6), round(slope_cent, 6), round(sd_resid_cent, 6),
            round(beta_sig, 6), round(sd_dev_resid, 6), round(r_unph, 6),
            round(r_gs, 6) if np.isfinite(r_gs) else "NA",
            round(slope_gs, 6) if np.isfinite(slope_gs) else "NA",
            round(gamma_extra, 6) if np.isfinite(gamma_extra) else "NA",
            round(sigma_extra, 6) if np.isfinite(sigma_extra) else "NA",
        ))

    save_tsv(
        "m1_phase",
        "depth panel shuffled adj_pairs ser_pair ser_per_cm short_c_n short_c_conc short_u_n short_u_conc short_orient_r long_c_n long_c_conc eps_pt rho_sw fit_rmse",
        phase_rows,
        out_dir,
    )
    save_tsv("m1_phase_bins", "depth panel shuffled d_lo d_hi d_mean n ok conc", bin_rows, out_dir)
    save_tsv(
        "m1_dst_shrinkage",
        "depth panel shuffled n_pairs r_centered slope_centered sd_resid_cent beta_signal sd_dev_resid r_unphased r_gs_cal slope_gs_cal gamma_extra sigma_extra",
        dst_rows,
        out_dir,
    )

    # Include-vs-omit stability on Module 1
    pstab_rows = []
    for d in M1_DEPTHS:
        pp = panel_phase[d]
        ori_r = corr_from_sums(pp["ox"], pp["oy"], pp["oxx"], pp["oyy"], pp["oxy"], pp["on"])
        Di = period_center(np.hstack(d_imp_list[(d, "include", False)]))
        Do = period_center(np.hstack(d_imp_list[(d, "omit", False)]))
        r_d = float(np.corrcoef(Di.ravel(), Do.ravel())[0, 1])
        sign_ag = float(((Di * Do) > 0).mean())
        pstab_rows.append((
            d, pp["n"], round(pp["ok"] / max(1, pp["n"]), 6),
            round(ori_r, 6) if np.isfinite(ori_r) else "NA",
            round(r_d, 6), round(sign_ag, 6),
        ))
    save_tsv("m1_panel_stability", "depth dhet_n inc_omit_dhet_conc inc_omit_orient_r inc_omit_dst_r inc_omit_dst_sign_agree", pstab_rows, out_dir)

    # --- Direct regional ranking on the 128 simulated individuals ---
    S_true_freq = period_centered_affinity(np.hstack(f_true_common))
    S_true_all = period_centered_affinity(np.hstack(f_true_all))
    S_true_dst = period_centered_affinity(D_true)
    S_true_h4 = period_centered_affinity(np.hstack(h4_true_full))
    S_true_h4r = period_centered_affinity(np.hstack(h4_true_res))

    rank_rows = []
    score_cache = {}
    for label, s_mat in [
        ("freq_common", S_true_freq),
        ("freq_all", S_true_all),
        ("Dst_phase", S_true_dst),
        ("freq_plus_Dst_loo", loo_ridge_combine(S_true_freq, S_true_dst)),
        ("freq_plus_Dst_zsum", zsum_combine(S_true_freq, S_true_dst)),
        ("hap4", S_true_h4),
        ("hap4_resid", S_true_h4r),
        ("freq_plus_hap4r_loo", loo_ridge_combine(S_true_freq, S_true_h4r)),
    ]:
        t1, tvr, sis, ag = rank_metrics(s_mat, S_true_freq)
        rank_rows.append(("true_phase", "truth", 0, label, round(t1, 3), round(tvr, 3), round(sis, 3), round(ag, 3)))

    for key in arm_keys:
        d, p, sh = key
        S_fc = period_centered_affinity(np.hstack(f_imp_common[key]))
        S_fa = period_centered_affinity(np.hstack(f_imp_all[key]))
        S_dp = period_centered_affinity(np.hstack(d_imp_list[key]))
        S_du = period_centered_affinity(np.hstack(d_unph_list[key]))
        S_h4 = period_centered_affinity(np.hstack(h4_imp_full[key]))
        S_h4r = period_centered_affinity(np.hstack(h4_imp_res[key]))
        mats = {
            "freq_common": S_fc,
            "freq_all": S_fa,
            "Dst_phase": S_dp,
            "Dst_unphased": S_du,
            "freq_plus_Dst_loo": loo_ridge_combine(S_fc, S_dp),
            "freq_plus_Dst_zsum": zsum_combine(S_fc, S_dp),
            "hap4": S_h4,
            "hap4_resid": S_h4r,
            "freq_plus_hap4r_loo": loo_ridge_combine(S_fc, S_h4r),
            "freq_plus_hap4r_zsum": zsum_combine(S_fc, S_h4r),
        }
        if not sh:
            score_cache[(d, p)] = mats
        for label, s_mat in mats.items():
            t1, tvr, sis, ag = rank_metrics(s_mat, S_true_freq)
            rank_rows.append((d, p, int(sh), label, round(t1, 3), round(tvr, 3), round(sis, 3), round(ag, 3)))
    save_tsv("m1_ranking", "depth panel shuffled method top1_of8 true_vs_rival_of56 sister_of8 agree_true_of224", rank_rows, out_dir)

    rev_rows = []
    for d in M1_DEPTHS:
        for label in score_cache[(d, "include")]:
            r56, r224 = count_reversals(score_cache[(d, "include")][label], score_cache[(d, "omit")][label])
            rev_rows.append((d, label, r56, r224))
    save_tsv("m1_reversals", "depth method rev_of56 rev_of224", rev_rows, out_dir)

    (Path(out_dir) / "m1_error_model.json").write_text(json.dumps(error_model, indent=2, sort_keys=True) + "\n")
    print("Module 1 evaluation complete.", flush=True)


def direct_high_depth_calls(rc, ac, min_dp=8, min_post=0.99, eps=BASE_ERR):
    """Call high-confidence direct diploid genotypes from unthinned full pileups."""
    dp = rc.astype(np.int64) + ac.astype(np.int64)
    r = rc.astype(np.float64)
    a = ac.astype(np.float64)
    ll0 = r * np.log(1.0 - eps) + a * np.log(eps)
    ll1 = (r + a) * np.log(0.5)
    ll2 = r * np.log(eps) + a * np.log(1.0 - eps)
    mx = np.maximum(np.maximum(ll0, ll1), ll2)
    e0, e1, e2 = np.exp(ll0 - mx), np.exp(ll1 - mx), np.exp(ll2 - mx)
    z = e0 + e1 + e2
    p0, p1, p2 = e0 / z, e1 / z, e2 / z
    post = np.stack([p0, p1, p2], axis=-1)
    call = np.argmax(post, axis=-1).astype(np.int8)
    ok = (dp >= min_dp) & (post.max(-1) >= min_post)
    return np.where(ok, call, -1).astype(np.int8)


def eval_module2(chroms, imp_root, out_dir):
    imp_root = Path(imp_root)
    samples = read_tsv(Path(out_dir) / "m2_samples.tsv")
    n_s = len(samples)
    strata = [r["stratum"] for r in samples]
    high5 = [i for i, r in enumerate(samples) if float(r["dp_full"]) >= 5.0]

    # Per-sample accumulators
    geno = {(si, d, p): {"n": 0, "gp99": 0, "dir_n": 0, "dir_ok": 0, "het_tp": 0, "het_tr": 0, "het_pr": 0}
            for si in range(n_s) for d, p in M2_ARMS}
    pstab = {(si, d): {"ok": 0, "n": 0, "ox": 0.0, "oy": 0.0, "oxx": 0.0, "oyy": 0.0, "oxy": 0.0, "on": 0}
             for si in range(n_s) for d in M2_DEPTHS}
    vs_full = {(si, d, p): {"ok": 0, "n": 0} for si in high5 for d, p in M2_ARMS}

    for c in chroms:
        folder = W / f"chr{c}"
        with np.load(folder / "grid.npz") as g, np.load(folder / "m2_data.npz") as md:
            tv_idx = g["tv_idx"]
            cm_tv = g["cm"][tv_idx]
            maf_tv = np.minimum(g["freq"][tv_idx], 1.0 - g["freq"][tv_idx])
            r_full_tv = md["r_full"][:, tv_idx]
            a_full_tv = md["a_full"][:, tv_idx]

        common_local = np.flatnonzero(maf_tv >= 0.05)
        cm_c = cm_tv[common_local]
        sl, sr = pair_indices(cm_c, *BANDS["short"])
        g_dir_c = direct_high_depth_calls(r_full_tv[:, common_local], a_full_tv[:, common_local])

        cache = {}
        for d, p in M2_ARMS:
            tag = arm_tag(d, p, False)
            g_pr_c = np.empty((n_s, len(common_local)), dtype=np.int8)
            o_pr_c = np.empty((n_s, len(common_local)), dtype=np.int8)
            h_pr_c = np.empty((n_s, len(common_local)), dtype=np.float64)
            for si in range(n_s):
                with np.load(imp_root / f"chr{c}" / "m2" / f"{tag}_{si}.npz") as z:
                    gt = z["gt"][tv_idx][common_local]
                    gp = z["gp"][tv_idx][common_local].astype(np.float64)
                gp /= np.maximum(gp.sum(1, keepdims=True), 1e-12)
                g_call = np.argmax(gp, axis=1).astype(np.int8)
                o_call = (gt[:, 0] - gt[:, 1]).astype(np.int8)
                h_call = gp[:, 1] * o_call
                g_pr_c[si] = g_call
                o_pr_c[si] = o_call
                h_pr_c[si] = h_call

                acc = geno[(si, d, p)]
                acc["n"] += len(common_local)
                acc["gp99"] += int((gp.max(1) >= 0.99).sum())
                dm = g_dir_c[si] >= 0
                if dm.any():
                    gd = g_dir_c[si][dm]
                    gc = g_call[dm]
                    acc["dir_n"] += int(dm.sum())
                    acc["dir_ok"] += int((gd == gc).sum())
                    acc["het_tp"] += int(((gd == 1) & (gc == 1)).sum())
                    acc["het_tr"] += int((gd == 1).sum())
                    acc["het_pr"] += int((gc == 1).sum())
            cache[(d, p)] = (g_pr_c, o_pr_c, h_pr_c)

        # Include-vs-omit pair phase stability per sample & depth
        for d in M2_DEPTHS:
            gi, oi, hi = cache[(d, "include")]
            go, oo, ho = cache[(d, "omit")]
            for st in range(0, len(sl), 3000):
                s = slice(st, st + 3000)
                il, ir = sl[s], sr[s]
                dh = (gi[:, il] == 1) & (gi[:, ir] == 1) & (go[:, il] == 1) & (go[:, ir] == 1)
                ag = (oi[:, il] * oi[:, ir]) == (oo[:, il] * oo[:, ir])
                xi = hi[:, il] * hi[:, ir]
                yo = ho[:, il] * ho[:, ir]
                for si in range(n_s):
                    ps = pstab[(si, d)]
                    ps["ok"] += int((dh[si] & ag[si]).sum())
                    ps["n"] += int(dh[si].sum())
                    ps["ox"] += float(xi[si].sum())
                    ps["oy"] += float(yo[si].sum())
                    ps["oxx"] += float((xi[si] * xi[si]).sum())
                    ps["oyy"] += float((yo[si] * yo[si]).sum())
                    ps["oxy"] += float((xi[si] * yo[si]).sum())
                    ps["on"] += len(il)

        # Concordance against full_include on the 5 high-depth (>= 5x) genomes
        gf, of_, _ = cache[("full", "include")]
        for d, p in M2_ARMS:
            gc, oc, _ = cache[(d, p)]
            for st in range(0, len(sl), 3000):
                s = slice(st, st + 3000)
                il, ir = sl[s], sr[s]
                dh = (gf[:, il] == 1) & (gf[:, ir] == 1) & (gc[:, il] == 1) & (gc[:, ir] == 1)
                ag = (of_[:, il] * of_[:, ir]) == (oc[:, il] * oc[:, ir])
                for si in high5:
                    vf = vs_full[(si, d, p)]
                    vf["ok"] += int((dh[si] & ag[si]).sum())
                    vf["n"] += int(dh[si].sum())

    def corr_s(ps):
        n = ps["on"]
        vx = ps["oxx"] - ps["ox"] * ps["ox"] / max(1, n)
        vy = ps["oyy"] - ps["oy"] * ps["oy"] / max(1, n)
        if n < 2 or vx <= 0 or vy <= 0:
            return float("nan")
        return float((ps["oxy"] - ps["ox"] * ps["oy"] / n) / np.sqrt(vx * vy))

    # Per-sample output
    per_rows = []
    for si, rec in enumerate(samples):
        for d in M2_DEPTHS:
            gi = geno[(si, d, "include")]
            go = geno[(si, d, "omit")]
            ps = pstab[(si, d)]
            vf = vs_full.get((si, d, "include"), {"ok": 0, "n": 0})
            per_rows.append((
                rec["sample"], rec["stratum"], d,
                round(gi["gp99"] / max(1, gi["n"]), 5),
                round(go["gp99"] / max(1, go["n"]), 5),
                gi["dir_n"],
                round(gi["dir_ok"] / max(1, gi["dir_n"]), 5) if gi["dir_n"] else "NA",
                round(gi["het_tp"] / max(1, gi["het_tr"]), 5) if gi["het_tr"] else "NA",
                ps["n"],
                round(ps["ok"] / max(1, ps["n"]), 5) if ps["n"] else "NA",
                round(corr_s(ps), 5) if np.isfinite(corr_s(ps)) else "NA",
                vf["n"],
                round(vf["ok"] / max(1, vf["n"]), 5) if vf["n"] else "NA",
            ))
    save_tsv(
        "m2_per_sample",
        "sample stratum depth gp99_inc gp99_omit dir_n dir_conc_inc het_rec_inc dhet_n inc_omit_dhet_conc inc_omit_orient_r vs_full_n vs_full_conc",
        per_rows,
        out_dir,
    )

    # Stratum & overall summaries
    strat_rows = []
    groups = [("all", list(range(n_s)))] + [
        (st, [i for i, s in enumerate(strata) if s == st])
        for st in ("late_europe", "prehistoric_we", "non_eur_steppe")
    ]
    for gname, idxs in groups:
        for d in M2_DEPTHS:
            gp_i = sum(geno[(i, d, "include")]["gp99"] for i in idxs) / max(1, sum(geno[(i, d, "include")]["n"] for i in idxs))
            gp_o = sum(geno[(i, d, "omit")]["gp99"] for i in idxs) / max(1, sum(geno[(i, d, "omit")]["n"] for i in idxs))
            dn = sum(geno[(i, d, "include")]["dir_n"] for i in idxs)
            dok = sum(geno[(i, d, "include")]["dir_ok"] for i in idxs)
            htp = sum(geno[(i, d, "include")]["het_tp"] for i in idxs)
            htr = sum(geno[(i, d, "include")]["het_tr"] for i in idxs)
            hpr = sum(geno[(i, d, "include")]["het_pr"] for i in idxs)
            dn_o = sum(geno[(i, d, "omit")]["dir_n"] for i in idxs)
            dok_o = sum(geno[(i, d, "omit")]["dir_ok"] for i in idxs)
            htp_o = sum(geno[(i, d, "omit")]["het_tp"] for i in idxs)
            htr_o = sum(geno[(i, d, "omit")]["het_tr"] for i in idxs)
            pn = sum(pstab[(i, d)]["n"] for i in idxs)
            pok = sum(pstab[(i, d)]["ok"] for i in idxs)
            p_agg = {k: sum(pstab[(i, d)][k] for i in idxs) for k in ("ox", "oy", "oxx", "oyy", "oxy", "on")}
            r_ori = corr_s(p_agg)
            hi_in = [i for i in idxs if i in high5]
            vfn = sum(vs_full[(i, d, "include")]["n"] for i in hi_in)
            vfok = sum(vs_full[(i, d, "include")]["ok"] for i in hi_in)
            vfn_o = sum(vs_full[(i, d, "omit")]["n"] for i in hi_in)
            vfok_o = sum(vs_full[(i, d, "omit")]["ok"] for i in hi_in)
            strat_rows.append((
                gname, len(idxs), d,
                round(gp_i, 6), round(gp_o, 6),
                dn,
                round(dok / max(1, dn), 6) if dn else "NA",
                round(htp / max(1, htr), 6) if htr else "NA",
                round(htp / max(1, hpr), 6) if hpr else "NA",
                round(dok_o / max(1, dn_o), 6) if dn_o else "NA",
                round(htp_o / max(1, htr_o), 6) if htr_o else "NA",
                pn, round(pok / max(1, pn), 6) if pn else "NA",
                round(r_ori, 6) if np.isfinite(r_ori) else "NA",
                vfn, round(vfok / max(1, vfn), 6) if vfn else "NA",
                round(vfok_o / max(1, vfn_o), 6) if vfn_o else "NA",
            ))
    save_tsv(
        "m2_calibration",
        "stratum n_samples depth gp99_inc gp99_omit dir_n dir_conc_inc het_rec_inc het_prec_inc dir_conc_omit het_rec_omit dhet_n inc_omit_dhet_conc inc_omit_orient_r vs_full_n vs_full_inc vs_full_omit",
        strat_rows,
        out_dir,
    )
    print("Module 2 evaluation complete.", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chroms", type=int, nargs="+", default=list(CHROMS))
    ap.add_argument("--imp-root", default=str(W / "imp"))
    ap.add_argument("--out-dir", default=str(OUT))
    ap.add_argument("--modules", nargs="+", default=["m1", "m2"])
    args = ap.parse_args()
    if "m1" in args.modules:
        eval_module1(args.chroms, args.imp_root, args.out_dir)
    if "m2" in args.modules:
        eval_module2(args.chroms, args.imp_root, args.out_dir)


if __name__ == "__main__":
    main()
