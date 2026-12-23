"""Factored inheritance-state and phase-orientation likelihood models.

Extends Study 38/39 single-site likelihoods into a factored latent process
(z_t, phi_t) over fine genetic-map bins, implementing:
  - sumprod:    Exact O(B * S) cutpoint-marginalized structured DP over 5 hypotheses
  - viterbi_dp: Exact O(B * S) penalized max-score DP over the same 5 hypotheses
  - fhmm:       Exact O(B * S) unconstrained rank-2 factorial HMM (forward-backward)
  - enum:       Explicit O(B^2 * S) cutpoint-pair enumeration (reference & timing)
"""
from functools import lru_cache
from itertools import product
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
STUDY38 = ROOT.parent / "38_shared_copy"
STUDY39 = ROOT.parent / "39_phased_copy"
for _p in (STUDY38, STUDY39):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from likelihood import assignments, channels, grid, posterior, signature  # noqa: E402
from prepare import require  # noqa: E402

HYPOTHESES = (
    "continuous",
    "phase_error",
    "genuine_boundary",
    "combined",
    "background_subgroup",
)
CLASSES = HYPOTHESES + ("unresolved",)
NEG_INF = -1e300


def _carriers(rows, label):
    return sum(1 << i for i, row in enumerate(rows) if label in row)


def _lse(arr, axis=-1):
    """Numerically stable logsumexp returning -inf on all-(-inf) slices."""
    arr = np.asarray(arr, dtype=np.float64)
    if arr.shape[axis] == 0:
        out_shape = list(arr.shape)
        out_shape.pop(axis)
        return np.full(out_shape, -np.inf, dtype=np.float64)
    m = np.max(arr, axis=axis, keepdims=True)
    finite = np.isfinite(m)
    safe = np.where(finite, arr - np.where(finite, m, 0.0), -np.inf)
    s = np.sum(np.exp(safe), axis=axis, keepdims=True)
    with np.errstate(divide="ignore"):
        res = np.where(finite & (s > 0), m + np.log(s), -np.inf)
    return np.squeeze(res, axis=axis)


def _acc_lse(arr, axis=0):
    """Cumulative logaddexp along an axis."""
    return np.logaddexp.accumulate(arr, axis=axis)


def _logsubexp(a, b):
    """Stable log(max(0, exp(a) - exp(b)))."""
    if not np.isfinite(a):
        return -np.inf
    if not np.isfinite(b):
        return float(a)
    if b >= a - 1e-12:
        return -np.inf
    return float(a + math.log1p(-math.exp(b - a)))


def _credible_interval(probs, edges_cm, level=0.90):
    """Equal-tailed central credible interval and MAP/mean from cutpoint posterior."""
    p = np.asarray(probs, dtype=np.float64)
    total = p.sum()
    if total <= 0 or not np.isfinite(total):
        return dict(map_cm=float("nan"), mean_cm=float("nan"),
                    ci_lo=float("nan"), ci_hi=float("nan"), ci_width=float("nan"))
    p = p / total
    cdf = np.cumsum(p)
    alpha = (1.0 - level) / 2.0
    lo_idx = int(np.searchsorted(cdf, alpha))
    hi_idx = int(np.searchsorted(cdf, 1.0 - alpha))
    lo_idx = min(lo_idx, len(edges_cm) - 1)
    hi_idx = min(hi_idx, len(edges_cm) - 1)
    return dict(
        map_cm=float(edges_cm[int(np.argmax(p))]),
        mean_cm=float(np.dot(p, edges_cm)),
        ci_lo=float(edges_cm[lo_idx]),
        ci_hi=float(edges_cm[hi_idx]),
        ci_width=float(edges_cm[hi_idx] - edges_cm[lo_idx]),
    )


class FactoredModel:
    """Site-likelihood tables and factored inference for an arbitrary P/D/S layout."""

    def __init__(self, layout, error=0.01):
        self.layout = layout
        self.error = float(error)
        self.n = len(layout)
        self.phased_cols = tuple(i for i, k in enumerate(layout) if k == "P")
        self.k_phased = len(self.phased_cols)
        require(self.k_phased >= 1, "FactoredModel requires at least one phased column")
        self.n_phi = 1 << self.k_phased

        base_states = assignments(self.n)
        # Preserve physical-copy continuity across single-participant crossovers:
        # for noncommon opposite-copy bridges on a phased participant (where both
        # copies connect to distinct nonempty partner subsets), retain both
        # copy-0-preserving orientations so a single crossover in either partner
        # is represented under constant phase orientation (M2) without falsely
        # forcing a coincident phase switch (M3).
        expanded = []
        seen_rows = set()
        for r in base_states:
            if r not in seen_rows:
                expanded.append(r)
                seen_rows.add(r)
            if set.intersection(*map(set, r)):
                continue
            for col in self.phased_cols:
                a, b = r[col]
                sa = {i for i in range(self.n) if i != col and a in r[i]}
                sb = {i for i in range(self.n) if i != col and b in r[i]}
                if sa and sb and sa != sb:
                    swapped = r[:col] + ((b, a),) + r[col + 1 :]
                    if swapped not in seen_rows:
                        expanded.append(swapped)
                        seen_rows.add(swapped)

        self.states = expanded
        self.n_states = len(self.states)
        self.names = [
            "/".join("".join(chr(65 + x) for x in person) for person in r)
            for r in self.states
        ]

        # Partition states into common (C) vs noncommon (N), and track phase asymmetry
        self.is_common = np.zeros(self.n_states, dtype=bool)
        self.asym = np.zeros((self.n_states, self.k_phased), dtype=bool)
        self.common_side = np.full((self.n_states, self.k_phased), -2, dtype=int)
        self.absent = [[] for _ in range(self.n)]
        self.opposite_bridge = np.zeros(self.n_states, dtype=bool)

        for j, r in enumerate(self.states):
            common = set.intersection(*map(set, r))
            if common:
                self.is_common[j] = True
            for slot, col in enumerate(self.phased_cols):
                a, b = r[col]
                self.asym[j, slot] = _carriers(r, a) != _carriers(r, b)
                if len(common) == 1:
                    c0 = next(iter(common))
                    self.common_side[j, slot] = r[col].index(c0)
                elif len(common) == 2:
                    self.common_side[j, slot] = -1
            for i, pair in enumerate(r):
                others = r[:i] + r[i + 1 :]
                if set(pair).isdisjoint(set().union(*others)) and set.intersection(*map(set, others)):
                    self.absent[i].append(j)
            if not common:
                # Opposite-copy bridge on phased col 0
                a0, b0 = r[self.phased_cols[0]]
                left_c = {i for i, row in enumerate(r) if i != self.phased_cols[0] and a0 in row}
                right_c = {i for i, row in enumerate(r) if i != self.phased_cols[0] and b0 in row}
                if left_c and right_c and len(left_c | right_c) > 1:
                    self.opposite_bridge[j] = True

        self.C = np.flatnonzero(self.is_common)
        self.N = np.flatnonzero(~self.is_common)
        self.C_asym = [np.flatnonzero(self.is_common & self.asym[:, r]) for r in range(self.k_phased)]
        self.N_asym = [np.flatnonzero((~self.is_common) & self.asym[:, r]) for r in range(self.k_phased)]
        self.null = next(i for i, r in enumerate(self.states) if len(signature(r)) == 2 * self.n)

        # Build exact single-site likelihood table: (99 * alphabet_size, n_states, n_phi)
        sizes = [{"P": 4, "D": 3, "S": 2}[k] for k in layout]
        self.strides = np.array([np.prod(sizes[i + 1 :], dtype=int) for i in range(self.n)])
        self.size = int(np.prod(sizes))
        f = np.arange(1, 100)[:, None] / 100.0
        a = 1.0 - self.error
        e = self.error
        ordered = np.kron(np.array([[a, e], [e, a]]), np.array([[a, e], [e, a]]))
        dip_ch = channels(True, self.error)
        hap_ch = channels(False, self.error)

        lut = np.empty((99, self.size, self.n_states, self.n_phi), dtype=np.float64)
        phased_map = {col: slot for slot, col in enumerate(self.phased_cols)}
        for j, r in enumerate(self.states):
            count = len(signature(r))
            h = np.array(list(product([0, 1], repeat=count)), dtype=np.int8)
            ones = h.sum(axis=1)
            prior = (f ** ones) * ((1.0 - f) ** (count - ones))
            for phi in range(self.n_phi):
                mass = np.ones((len(h), 1), dtype=np.float64)
                for col, (kind, pair) in enumerate(zip(layout, r)):
                    if kind == "P":
                        slot = phased_map[col]
                        p0, p1 = (pair[1], pair[0]) if ((phi >> slot) & 1) else pair
                        obs = ordered[2 * h[:, p0] + h[:, p1]]
                    elif kind == "D":
                        obs = dip_ch[h[:, pair[0]] + h[:, pair[1]]]
                    else:
                        obs = hap_ch[h[:, pair[0]] + h[:, pair[1]]]
                    mass = (mass[:, :, None] * obs[:, None, :]).reshape(len(h), -1)
                lut[:, :, j, phi] = prior @ mass

        require(np.allclose(lut.sum(axis=1), 1.0, rtol=1e-10), "unnormalized probabilities")
        null_p = lut[:, :, self.null : self.null + 1, 0:1]
        self.log = np.log(lut / null_p).reshape(-1, self.n_states, self.n_phi)
        # Orientation-blind lookup averaging equally over all phi
        ratio = lut / null_p
        self.blind = np.log(ratio.mean(axis=3)).reshape(-1, self.n_states)

    def evidence(self, y, f, tv, x, n_bins):
        """Aggregate log-likelihood ratios into (2, n_bins, n_states, n_phi)."""
        keep = (y >= 0).all(axis=1)
        yk = y[keep]
        fk = f[keep]
        tvk = tv[keep].astype(int)
        xk = x[keep]
        ids = grid(fk) * self.size + yk @ self.strides
        bin_idx = np.clip(np.floor(xk * n_bins).astype(int), 0, n_bins - 1)
        flat_bins = n_bins * tvk + bin_idx
        counts = np.bincount(flat_bins, minlength=2 * n_bins).reshape(2, n_bins)

        # Eligibility uses Study 39 rule: >=16 per class and >=2 per half per class
        half_bins = 2 * tvk + (xk >= 0.5).astype(int)
        half_counts = np.bincount(half_bins, minlength=4).reshape(2, 2)
        ts = int(half_counts[0].sum())
        trans = int(half_counts[1].sum())
        eligible = min(ts, trans) >= 16 and int(half_counts.min()) >= 2

        order = np.argsort(flat_bins, kind="stable")
        ix = ids[order]
        nonempty = np.flatnonzero(counts.ravel())
        start = np.cumsum(counts.ravel()[nonempty]) - counts.ravel()[nonempty]
        E = np.zeros((2 * n_bins, self.n_states, self.n_phi), dtype=np.float64)
        if len(ix):
            E[nonempty] = np.add.reduceat(self.log[ix], start, axis=0)
        return counts, eligible, E.reshape(2, n_bins, self.n_states, self.n_phi)

    # ------------------------------------------------------------------
    # Exact O(B * S) cutpoint-marginalized sum-product DP (Primary)
    # ------------------------------------------------------------------
    def _prefixes(self, L):
        """Prefix and suffix sums of shape (B+1, S, n_phi)."""
        B = L.shape[0]
        prefix = np.zeros((B + 1, self.n_states, self.n_phi), dtype=np.float64)
        prefix[1:] = np.cumsum(L, axis=0)
        total = prefix[B]
        suffix = total[None, :, :] - prefix
        return prefix, suffix, total

    def _combined_dir_sumprod(self, prefix, suffix, Z_left, Z_right, Z_left_asym, Z_right_asym):
        """Exact O(B * S) sum-product for one boundary direction (left->right).

        Returns:
          log_sum_b:   (K,) unnormalized log-sum for each boundary cut b in 1..K
          log_sum_s:   (K,) unnormalized log-sum for each phase switch cut s in 1..K
          order_logs:  dict(s_lt_b, s_eq_b, s_gt_b) unnormalized log-sums
          valid_count: int exact number of valid (b, s, z_L, z_R, phi, r) tuples
        """
        B = prefix.shape[0] - 1
        K = B - 1
        p = prefix[1:B]  # (K, S, n_phi) for cuts 1..K
        q = suffix[1:B]  # (K, S, n_phi) for cuts 1..K

        # Precompute state logsumexps over full Z_left and Z_right
        lse_pL_all = _lse(p[:, Z_left, :], axis=1)  # (K, n_phi)
        lse_qR_all = _lse(q[:, Z_right, :], axis=1)  # (K, n_phi)

        b_terms = []
        s_terms = []
        lt_terms, eq_terms, gt_terms = [], [], []
        valid_count = 0

        for r in range(self.k_phased):
            ZLa = Z_left_asym[r]
            ZRa = Z_right_asym[r]
            flip = np.arange(self.n_phi) ^ (1 << r)
            nLa, nRa = len(ZLa), len(ZRa)
            nL, nR = len(Z_left), len(Z_right)

            # Subcase 1: s < b (switch strictly in left region; z_L in ZLa, z_R in Z_right)
            if K >= 2 and nLa > 0 and nR > 0:
                valid_count += self.n_phi * (K * (K - 1) // 2) * nLa * nR
                # D_L[s, z_L, phi] = prefix[s, z_L, phi] - prefix[s, z_L, phi']
                pLa = p[:, ZLa, :]
                pLa_f = pLa[:, :, flip]
                D_L = pLa - pLa_f  # (K, nLa, n_phi)
                # Running lse over s = 0..b-1 (1-based: s <= b-1)
                P_L = np.full_like(D_L, -np.inf)
                P_L[1:] = _acc_lse(D_L[:-1], axis=0)
                # For each b: lse_{z_L in ZLa}(p[b, z_L, phi'] + P_L[b, z_L, phi]) + lse_{z_R}(q[b, z_R, phi'])
                b_lt = _lse(pLa_f + P_L, axis=1) + lse_qR_all[:, flip]  # (K, n_phi)
                b_terms.append(_lse(b_lt, axis=1))
                lt_terms.append(_lse(b_lt.ravel()))

                # Exact marginal over s for s < b:
                # For each s: lse_{z_L in ZLa}(D_L[s, z_L, phi] + lse_{b > s}(p[b, z_L, phi'] + lse_qR_all[b, phi']))
                B_tail = pLa_f + lse_qR_all[:, None, flip]  # (K, nLa, n_phi)
                R_tail = np.full_like(B_tail, -np.inf)
                R_tail[:-1] = _acc_lse(B_tail[1:][::-1], axis=0)[::-1]
                s_lt = _lse(D_L + R_tail, axis=1)  # (K, n_phi)
                s_terms.append(_lse(s_lt, axis=1))

            # Subcase 2: s == b (coincident; requires BOTH z_L in ZLa and z_R in ZRa)
            if K >= 1 and nLa > 0 and nRa > 0:
                valid_count += self.n_phi * K * nLa * nRa
                lse_pLa = _lse(p[:, ZLa, :], axis=1)  # (K, n_phi)
                lse_qRa_f = _lse(q[:, ZRa, :][:, :, flip], axis=1)  # (K, n_phi)
                bs_eq = lse_pLa + lse_qRa_f  # (K, n_phi)
                vec_eq = _lse(bs_eq, axis=1)  # (K,)
                b_terms.append(vec_eq)
                s_terms.append(vec_eq)
                eq_terms.append(_lse(vec_eq))

            # Subcase 3: s > b (switch strictly in right region; z_L in Z_left, z_R in ZRa)
            if K >= 2 and nL > 0 and nRa > 0:
                valid_count += self.n_phi * (K * (K - 1) // 2) * nL * nRa
                pRa = p[:, ZRa, :]
                qRa_f = q[:, ZRa, :][:, :, flip]
                D_R = pRa + qRa_f  # (K, nRa, n_phi)
                Q_R = np.full_like(D_R, -np.inf)
                Q_R[:-1] = _acc_lse(D_R[1:][::-1], axis=0)[::-1]
                b_gt = lse_pL_all + _lse(Q_R - pRa, axis=1)  # (K, n_phi)
                b_terms.append(_lse(b_gt, axis=1))
                gt_terms.append(_lse(b_gt.ravel()))

                # Exact marginal over s for s > b:
                # For each s: lse_{z_R in ZRa}(D_R[s, z_R, phi] + lse_{b < s}(lse_pL_all[b, phi] - p[b, z_R, phi]))
                B_head = lse_pL_all[:, None, :] - pRa  # (K, nRa, n_phi)
                L_head = np.full_like(B_head, -np.inf)
                L_head[1:] = _acc_lse(B_head[:-1], axis=0)
                s_gt = _lse(D_R + L_head, axis=1)  # (K, n_phi)
                s_terms.append(_lse(s_gt, axis=1))

        def _combine_vecs(vecs):
            if not vecs:
                return np.full(K, -np.inf, dtype=np.float64)
            return _lse(np.stack(vecs, axis=0), axis=0)

        log_b = _combine_vecs(b_terms)
        log_s = _combine_vecs(s_terms)
        orders = dict(
            s_lt_b=float(_lse(lt_terms)) if lt_terms else -np.inf,
            s_eq_b=float(_lse(eq_terms)) if eq_terms else -np.inf,
            s_gt_b=float(_lse(gt_terms)) if gt_terms else -np.inf,
        )
        return log_b, log_s, orders, valid_count

    def sumprod(self, E_view, span_cm, tau=1.0, class_priors=None, need_per_bin=False):
        """Exact cutpoint-marginalized inference over the 5 competing hypotheses."""
        L = E_view * float(tau)
        B = L.shape[0]
        K = B - 1
        edges_cm = (np.arange(1, B, dtype=np.float64) / B) * float(span_cm)
        prefix, suffix, total = self._prefixes(L)
        p = prefix[1:B]
        q = suffix[1:B]

        # M0: continuous (z in C, constant phi)
        tot_C = total[self.C, :]
        m0_norm = math.log(len(self.C) * self.n_phi)
        ll_cont = float(_lse(tot_C.ravel()) - m0_norm)

        # M1: phase_error (z in C_asym[r], 1 phase switch at s)
        m1_s_vecs = []
        m1_count = 0
        for r in range(self.k_phased):
            Ca = self.C_asym[r]
            if len(Ca) == 0:
                continue
            flip = np.arange(self.n_phi) ^ (1 << r)
            m1_count += len(Ca) * self.n_phi * K
            sc = p[:, Ca, :] + q[:, Ca, :][:, :, flip]  # (K, |Ca|, n_phi)
            m1_s_vecs.append(_lse(sc.reshape(K, -1), axis=1))
        if m1_count > 0:
            m1_log_s = _lse(np.stack(m1_s_vecs, axis=0), axis=0)
            ll_phase = float(_lse(m1_log_s) - math.log(m1_count))
            p_s_phase = np.exp(m1_log_s - _lse(m1_log_s))
        else:
            ll_phase = -np.inf
            p_s_phase = np.zeros(K, dtype=np.float64)

        # M2: genuine_boundary (1 C <-> N boundary at b, constant phi)
        lse_pC = _lse(p[:, self.C, :], axis=1)  # (K, n_phi)
        lse_pN = _lse(p[:, self.N, :], axis=1)
        lse_qC = _lse(q[:, self.C, :], axis=1)
        lse_qN = _lse(q[:, self.N, :], axis=1)
        m2_left_b = _lse(lse_pC + lse_qN, axis=1)  # (K,)
        m2_right_b = _lse(lse_pN + lse_qC, axis=1)  # (K,)
        m2_count = 2 * K * self.n_phi * len(self.C) * len(self.N)
        m2_total_b = np.logaddexp(m2_left_b, m2_right_b)
        ll_bound = float(_lse(m2_total_b) - math.log(m2_count))
        m2_z = float(_lse(m2_total_b))
        p_b_bound = np.exp(m2_total_b - m2_z)
        p_left_bound = float(np.exp(_lse(m2_left_b) - m2_z))

        # M3: combined (1 C <-> N boundary at b AND 1 identifiable phase switch at s)
        lb_L, ls_L, ord_L, cnt_L = self._combined_dir_sumprod(
            prefix, suffix, self.C, self.N, self.C_asym, self.N_asym
        )
        lb_R, ls_R, ord_R, cnt_R = self._combined_dir_sumprod(
            prefix, suffix, self.N, self.C, self.N_asym, self.C_asym
        )
        m3_total_b = np.logaddexp(lb_L, lb_R)
        m3_total_s = np.logaddexp(ls_L, ls_R)
        m3_count = cnt_L + cnt_R
        m3_z = float(_lse(m3_total_b))
        ll_comb = float(m3_z - math.log(m3_count)) if m3_count > 0 else -np.inf
        p_b_comb = np.exp(m3_total_b - m3_z) if np.isfinite(m3_z) else np.zeros(K)
        p_s_comb = np.exp(m3_total_s - _lse(m3_total_s)) if np.isfinite(m3_z) else np.zeros(K)
        p_left_comb = float(np.exp(_lse(lb_L) - m3_z)) if np.isfinite(m3_z) else 0.5
        ord_comb = {
            k: float(np.exp(np.logaddexp(ord_L[k], ord_R[k]) - m3_z)) if np.isfinite(m3_z) else 0.0
            for k in ("s_lt_b", "s_eq_b", "s_gt_b")
        }

        # M4: background_subgroup (4 equally weighted submodels strictly within N)
        #   4a: static N (0,0)
        tot_N = total[self.N, :]
        ll_bg_00 = float(_lse(tot_N.ravel()) - math.log(len(self.N) * self.n_phi))
        #   4b: static N + 1 identifiable phase switch (0,1)
        m4_01_vecs, m4_01_cnt = [], 0
        for r in range(self.k_phased):
            Na = self.N_asym[r]
            if len(Na) == 0:
                continue
            flip = np.arange(self.n_phi) ^ (1 << r)
            m4_01_cnt += len(Na) * self.n_phi * K
            sc = p[:, Na, :] + q[:, Na, :][:, :, flip]
            m4_01_vecs.append(_lse(sc.ravel()))
        ll_bg_01 = float(_lse(m4_01_vecs) - math.log(m4_01_cnt)) if m4_01_cnt else -np.inf
        #   4c: N -> N change, constant phi (1,0)
        ll_bg_10 = float(_lse((lse_pN + lse_qN).ravel()) - math.log(K * self.n_phi * len(self.N) * len(self.N)))
        #   4d: N -> N change + 1 identifiable phase switch (1,1)
        lb_NN, _, _, cnt_NN = self._combined_dir_sumprod(
            prefix, suffix, self.N, self.N, self.N_asym, self.N_asym
        )
        ll_bg_11 = float(_lse(lb_NN) - math.log(cnt_NN)) if cnt_NN else -np.inf
        bg_parts = [x for x in (ll_bg_00, ll_bg_01, ll_bg_10, ll_bg_11) if np.isfinite(x)]
        ll_bg = float(_lse(bg_parts) - math.log(len(bg_parts)))

        lls = np.array([ll_cont, ll_phase, ll_bound, ll_comb, ll_bg], dtype=np.float64)
        priors = np.full(5, 0.2, dtype=np.float64) if class_priors is None else np.asarray(class_priors, dtype=np.float64)
        log_post_unnorm = lls + np.log(priors)
        log_z = float(_lse(log_post_unnorm))
        post = np.exp(log_post_unnorm - log_z)

        # Full-interval sharing log-odds margin (M0 U M1 vs M2 U M3 U M4)
        log_full = float(_lse(log_post_unnorm[:2]))
        log_nonfull = float(_lse(log_post_unnorm[2:]))
        full_margin = float(log_full - log_nonfull)

        # Posterior-averaged boundary & switch localization (conditional on event class)
        w_b = post[2] + post[3]
        p_b_any = (post[2] * p_b_bound + post[3] * p_b_comb) / w_b if w_b > 1e-15 else p_b_bound
        p_left_any = (post[2] * p_left_bound + post[3] * p_left_comb) / w_b if w_b > 1e-15 else p_left_bound
        w_s = post[1] + post[3]
        p_s_any = (post[1] * p_s_phase + post[3] * p_s_comb) / w_s if w_s > 1e-15 else p_s_phase

        out = dict(
            lls=dict(zip(HYPOTHESES, [float(v) for v in lls])),
            post=dict(zip(HYPOTHESES, [float(v) for v in post])),
            map_class=HYPOTHESES[int(np.argmax(post))],
            map_prob=float(np.max(post)),
            full_margin=full_margin,
            p_left_bound=p_left_bound,
            p_left_comb=p_left_comb,
            p_left_any=float(p_left_any),
            ord_comb=ord_comb,
            b_bound=_credible_interval(p_b_bound, edges_cm),
            b_comb=_credible_interval(p_b_comb, edges_cm),
            b_any=_credible_interval(p_b_any, edges_cm),
            s_phase=_credible_interval(p_s_phase, edges_cm),
            s_comb=_credible_interval(p_s_comb, edges_cm),
            s_any=_credible_interval(p_s_any, edges_cm),
            bg_sub=dict(static=ll_bg_00, static_sw=ll_bg_01, change=ll_bg_10, change_sw=ll_bg_11),
            # Per-bin probability that all n share a common copy
            bin_common=self._bin_common_prob(B, post, m2_left_b, m2_right_b, m2_z, lb_L, lb_R, m3_z),
        )
        if need_per_bin:
            out["bin_col0"] = self._bin_orientation_prob(
                L, prefix, suffix, total, post, lls, m1_count, m2_count, m3_count
            )
        return out

    def _bin_common_prob(self, B, post, m2_l, m2_r, m2_z, m3_l, m3_r, m3_z):
        """Exact per-bin posterior probability P(z_t in C | Y) for t = 0..B-1."""
        # Bin t is to the left of cut b (1..B-1) iff b > t (0-based cut idx c = b-1 >= t)
        # Bin t is to the right of cut b iff b <= t (0-based cut idx c = b-1 < t)
        prob = np.full(B, float(post[0] + post[1]), dtype=np.float64)
        for w, ll_l, ll_r, lz in ((post[2], m2_l, m2_r, m2_z), (post[3], m3_l, m3_r, m3_z)):
            if w <= 1e-15 or not np.isfinite(lz):
                continue
            pl = np.exp(ll_l - lz)  # length B-1, cut c represents boundary at bin c+1
            pr = np.exp(ll_r - lz)
            # For bin t: left cuts with b > t are indices t..B-2; right cuts with b <= t are 0..t-1
            left_cov = np.r_[np.cumsum(pl[::-1])[::-1], 0.0]
            right_cov = np.r_[0.0, np.cumsum(pr)]
            prob += float(w) * (left_cov + right_cov)
        return np.clip(prob, 0.0, 1.0)

    def _bin_orientation_prob(self, L, prefix, suffix, total, post, lls, m1_cnt, m2_cnt, m3_cnt):
        """Per-bin posterior P(observed col 0 of P0 carries common copy A | Y, z_t in C_or).

        Computed by exact per-hypothesis marginalization for M0, M1, M2, and via
        a fast constrained forward-backward pass over M3 when post[3] is nontrivial.
        Returns (B,) probabilities in [0, 1] (0.5 if no orientable common mass).
        """
        B = L.shape[0]
        K = B - 1
        p = prefix[1:B]
        q = suffix[1:B]
        C0 = self.C_asym[0]
        if len(C0) == 0:
            return np.full(B, 0.5, dtype=np.float64)

        # Indicator mask: for z in C0 and phi in 0..n_phi-1, is observed col 0 of P0 equal to A?
        col0_is_A = np.zeros((len(C0), self.n_phi), dtype=bool)
        for iz, z in enumerate(C0):
            cs = self.common_side[z, 0]
            for phi in range(self.n_phi):
                col0_is_A[iz, phi] = (cs ^ (phi & 1)) == 0

        num = np.zeros(B, dtype=np.float64)
        den = np.zeros(B, dtype=np.float64)

        # M0: continuous
        if post[0] > 1e-12:
            w0 = np.exp(total[C0, :] - _lse(total[self.C, :].ravel()))
            p_or = float(w0.sum())
            p_a = float(w0[col0_is_A].sum())
            num += post[0] * p_a
            den += post[0] * p_or

        # M1: phase_error
        if post[1] > 1e-12 and m1_cnt > 0:
            lz1 = lls[1] + math.log(m1_cnt)
            for r in range(self.k_phased):
                Ca = self.C_asym[r]
                if len(Ca) == 0:
                    continue
                flip = np.arange(self.n_phi) ^ (1 << r)
                # Restrict to states orientable in P0
                mask_c0 = self.asym[Ca, 0]
                if not np.any(mask_c0):
                    continue
                Ca0 = Ca[mask_c0]
                c0_flag = np.array(
                    [[(self.common_side[z, 0] ^ (phi & 1)) == 0 for phi in range(self.n_phi)] for z in Ca0]
                )
                c0_flag_f = c0_flag[:, flip]
                sc = np.exp(p[:, Ca0, :] + q[:, Ca0, :][:, :, flip] - lz1)  # (K, |Ca0|, n_phi)
                # For bin t: cuts s > t (idx >= t) use pre-switch phi; cuts s <= t (idx < t) use post-switch phi'
                pre_a = (sc * c0_flag[None, :, :]).sum(axis=(1, 2))
                post_a = (sc * c0_flag_f[None, :, :]).sum(axis=(1, 2))
                tot_s = sc.sum(axis=(1, 2))
                num += post[1] * (np.r_[np.cumsum(pre_a[::-1])[::-1], 0.0] + np.r_[0.0, np.cumsum(post_a)])
                den += post[1] * float(tot_s.sum())

        # M2: genuine_boundary
        if post[2] > 1e-12:
            lz2 = lls[2] + math.log(m2_cnt)
            lse_pN = _lse(p[:, self.N, :], axis=1)
            lse_qN = _lse(q[:, self.N, :], axis=1)
            # left: z_L in C0, z_R in N
            wL = np.exp(p[:, C0, :] + lse_qN[:, None, :] - lz2)  # (K, |C0|, n_phi)
            aL = (wL * col0_is_A[None, :, :]).sum(axis=(1, 2))
            dL = wL.sum(axis=(1, 2))
            num += post[2] * np.r_[np.cumsum(aL[::-1])[::-1], 0.0]
            den += post[2] * np.r_[np.cumsum(dL[::-1])[::-1], 0.0]
            # right: z_L in N, z_R in C0
            wR = np.exp(lse_pN[:, None, :] + q[:, C0, :] - lz2)
            aR = (wR * col0_is_A[None, :, :]).sum(axis=(1, 2))
            dR = wR.sum(axis=(1, 2))
            num += post[2] * np.r_[0.0, np.cumsum(aR)]
            den += post[2] * np.r_[0.0, np.cumsum(dR)]

        # M3: combined — exact per-bin orientation in O(B * S) via prefix/suffix marginalization
        if post[3] > 1e-12 and m3_cnt > 0:
            lz3 = lls[3] + math.log(m3_cnt)
            lse_pN = _lse(p[:, self.N, :], axis=1)
            lse_qN = _lse(q[:, self.N, :], axis=1)
            for r in range(self.k_phased):
                flip = np.arange(self.n_phi) ^ (1 << r)
                Ca = self.C_asym[r]
                Na = self.N_asym[r]
                # --- Left boundary (z_L in C, z_R in N): bin t is common iff b > t ---
                # 1) s < b: z_L in Ca (restrict to P0-asym)
                Ca0 = Ca[self.asym[Ca, 0]]
                if K >= 2 and len(Ca0) > 0:
                    c0_pre = np.array([[(self.common_side[z, 0] ^ (phi & 1)) == 0 for phi in range(self.n_phi)] for z in Ca0])
                    c0_post = c0_pre[:, flip]
                    pLa = p[:, Ca0, :]
                    pLa_f = pLa[:, :, flip]
                    D_L = pLa - pLa_f  # (K, n, n_phi)
                    B_tail = pLa_f + lse_qN[:, None, flip]
                    # For bin t:
                    #   - pre-switch (phi) if t < s < b: sum_{s > t} exp(D_L[s] + R_tail[s])
                    #   - post-switch (phi') if s <= t < b: sum_{s <= t} exp(D_L[s]) * sum_{b > t} exp(B_tail[b])
                    R_tail = np.full_like(B_tail, -np.inf)
                    R_tail[:-1] = _acc_lse(B_tail[1:][::-1], axis=0)[::-1]
                    w_pre_s = np.exp(D_L + R_tail - lz3)  # mass for each s (summed over b > s)
                    pre_a_s = (w_pre_s * c0_pre[None, :, :]).sum(axis=(1, 2))
                    pre_d_s = w_pre_s.sum(axis=(1, 2))
                    num += post[3] * np.r_[np.cumsum(pre_a_s[::-1])[::-1], 0.0]
                    den += post[3] * np.r_[np.cumsum(pre_d_s[::-1])[::-1], 0.0]

                    # For s <= t < b (1 <= t <= B-2):
                    P_le = _acc_lse(D_L, axis=0)  # P_le[t-1] = lse_{1 <= s <= t} D_L[s]
                    Q_gt = _acc_lse(B_tail[::-1], axis=0)[::-1]  # Q_gt[t] = lse_{b >= t+1} B_tail[b]
                    # For bin t in 1..B-2: s in 1..t (idx t-1), b in t+1..B-1 (idx t)
                    if B >= 3:
                        w_mid = np.exp(P_le[:-1] + Q_gt[1:] - lz3)  # (B-2, n, n_phi)
                        num[1:-1] += post[3] * (w_mid * c0_post[None, :, :]).sum(axis=(1, 2))
                        den[1:-1] += post[3] * w_mid.sum(axis=(1, 2))
                # 2) s == b: bin t < b uses pre-switch phi
                if len(Ca0) > 0 and len(Na) > 0:
                    c0_pre = np.array([[(self.common_side[z, 0] ^ (phi & 1)) == 0 for phi in range(self.n_phi)] for z in Ca0])
                    lse_qRa_f = _lse(q[:, Na, :][:, :, flip], axis=1)
                    w_eq = np.exp(p[:, Ca0, :] + lse_qRa_f[:, None, :] - lz3)
                    num += post[3] * np.r_[np.cumsum((w_eq * c0_pre[None, :, :]).sum(axis=(1, 2))[::-1])[::-1], 0.0]
                    den += post[3] * np.r_[np.cumsum(w_eq.sum(axis=(1, 2))[::-1])[::-1], 0.0]
                # 3) s > b: bin t < b uses pre-switch phi; z_L in C0, z_R in Na
                if K >= 2 and len(C0) > 0 and len(Na) > 0:
                    pRa = p[:, Na, :]
                    D_R = pRa + q[:, Na, :][:, :, flip]
                    Q_R = np.full_like(D_R, -np.inf)
                    Q_R[:-1] = _acc_lse(D_R[1:][::-1], axis=0)[::-1]
                    right_sum = _lse(Q_R - pRa, axis=1)  # (K, n_phi)
                    w_gt = np.exp(p[:, C0, :] + right_sum[:, None, :] - lz3)
                    num += post[3] * np.r_[np.cumsum((w_gt * col0_is_A[None, :, :]).sum(axis=(1, 2))[::-1])[::-1], 0.0]
                    den += post[3] * np.r_[np.cumsum(w_gt.sum(axis=(1, 2))[::-1])[::-1], 0.0]

                # --- Right boundary (z_L in N, z_R in C): bin t is common iff b <= t ---
                # 1) s < b: bin t >= b uses post-switch phi'; z_L in Na, z_R in C0
                if K >= 2 and len(Na) > 0 and len(C0) > 0:
                    pNa = p[:, Na, :]
                    D_L = pNa - pNa[:, :, flip]
                    P_L = np.full_like(D_L, -np.inf)
                    P_L[1:] = _acc_lse(D_L[:-1], axis=0)
                    left_sum = _lse(pNa[:, :, flip] + P_L, axis=1)  # (K, n_phi)
                    c0_post = col0_is_A[:, flip]
                    w_lt = np.exp(left_sum[:, None, :] + q[:, C0, :][:, :, flip] - lz3)
                    num += post[3] * np.r_[0.0, np.cumsum((w_lt * c0_post[None, :, :]).sum(axis=(1, 2)))]
                    den += post[3] * np.r_[0.0, np.cumsum(w_lt.sum(axis=(1, 2)))]
                # 2) s == b: bin t >= b uses post-switch phi'
                if len(Ca0) > 0 and len(Na) > 0:
                    c0_post = np.array([[(self.common_side[z, 0] ^ (phi & 1)) == 0 for phi in range(self.n_phi)] for z in Ca0])[:, flip]
                    lse_pNa = _lse(p[:, Na, :], axis=1)
                    w_eq = np.exp(lse_pNa[:, None, :] + q[:, Ca0, :][:, :, flip] - lz3)
                    num += post[3] * np.r_[0.0, np.cumsum((w_eq * c0_post[None, :, :]).sum(axis=(1, 2)))]
                    den += post[3] * np.r_[0.0, np.cumsum(w_eq.sum(axis=(1, 2)))]
                # 3) s > b: switch inside right C region (z_R in Ca0)
                if K >= 2 and len(Ca0) > 0:
                    c0_pre = np.array([[(self.common_side[z, 0] ^ (phi & 1)) == 0 for phi in range(self.n_phi)] for z in Ca0])
                    c0_post = c0_pre[:, flip]
                    pRa = p[:, Ca0, :]
                    qRa_f = q[:, Ca0, :][:, :, flip]
                    D_R = pRa + qRa_f
                    B_head = lse_pN[:, None, :] - pRa
                    L_head = np.full_like(B_head, -np.inf)
                    L_head[1:] = _acc_lse(B_head[:-1], axis=0)
                    # post-switch (phi') when b < s <= t: sum_{s <= t} exp(D_R[s] + L_head[s])
                    w_post_s = np.exp(D_R + L_head - lz3)
                    num += post[3] * np.r_[0.0, np.cumsum((w_post_s * c0_post[None, :, :]).sum(axis=(1, 2)))]
                    den += post[3] * np.r_[0.0, np.cumsum(w_post_s.sum(axis=(1, 2)))]
                    # pre-switch (phi) when b <= t < s (1 <= t <= B-2)
                    if B >= 3:
                        H_le = _acc_lse(B_head, axis=0)  # H_le[t-1] = lse_{b <= t} B_head[b]
                        T_gt = _acc_lse(D_R[::-1], axis=0)[::-1]  # T_gt[t] = lse_{s >= t+1} D_R[s]
                        w_mid = np.exp(H_le[:-1] + T_gt[1:] - lz3)
                        num[1:-1] += post[3] * (w_mid * c0_pre[None, :, :]).sum(axis=(1, 2))
                        den[1:-1] += post[3] * w_mid.sum(axis=(1, 2))

        return np.where(den > 1e-15, np.clip(num / np.where(den > 1e-15, den, 1.0), 0.0, 1.0), 0.5)

    # ------------------------------------------------------------------
    # Exact O(B * S) penalized max-score DP (Viterbi / Profile MAP)
    # ------------------------------------------------------------------
    def _combined_dir_viterbi(self, prefix, suffix, Z_left, Z_right, Z_left_asym, Z_right_asym):
        """Exact O(B * S) max-score DP for one boundary direction (left->right)."""
        B = prefix.shape[0] - 1
        K = B - 1
        p = prefix[1:B]
        q = suffix[1:B]

        max_pL_all = p[:, Z_left, :].max(axis=1)  # (K, n_phi)
        max_qR_all = q[:, Z_right, :].max(axis=1)  # (K, n_phi)

        best_val = -np.inf
        best_b, best_s, best_ord = -1, -1, "none"

        for r in range(self.k_phased):
            ZLa = Z_left_asym[r]
            ZRa = Z_right_asym[r]
            flip = np.arange(self.n_phi) ^ (1 << r)

            # Subcase 1: s < b
            if K >= 2 and len(ZLa) > 0:
                pLa = p[:, ZLa, :]
                pLa_f = pLa[:, :, flip]
                D_L = pLa - pLa_f  # (K, nLa, n_phi)
                P_L = np.full_like(D_L, -np.inf)
                P_L[1:] = np.maximum.accumulate(D_L[:-1], axis=0)
                score_b_z_phi = pLa_f + P_L + max_qR_all[:, None, flip]  # (K, nLa, n_phi)
                flat_idx = int(np.argmax(score_b_z_phi))
                val = float(score_b_z_phi.ravel()[flat_idx])
                if val > best_val:
                    b_i, z_i, phi_i = np.unravel_index(flat_idx, score_b_z_phi.shape)
                    s_i = int(np.argmax(D_L[:b_i, z_i, phi_i]))
                    best_val, best_b, best_s, best_ord = val, int(b_i) + 1, s_i + 1, "s_lt_b"

            # Subcase 2: s == b
            if K >= 1 and len(ZLa) > 0 and len(ZRa) > 0:
                score_eq = p[:, ZLa, :].max(axis=1) + q[:, ZRa, :][:, :, flip].max(axis=1)
                flat_idx = int(np.argmax(score_eq))
                val = float(score_eq.ravel()[flat_idx])
                if val > best_val:
                    b_i, _ = np.unravel_index(flat_idx, score_eq.shape)
                    best_val, best_b, best_s, best_ord = val, int(b_i) + 1, int(b_i) + 1, "s_eq_b"

            # Subcase 3: s > b
            if K >= 2 and len(ZRa) > 0:
                pRa = p[:, ZRa, :]
                D_R = pRa + q[:, ZRa, :][:, :, flip]  # (K, nRa, n_phi)
                Q_R = np.full_like(D_R, -np.inf)
                Q_R[:-1] = np.maximum.accumulate(D_R[1:][::-1], axis=0)[::-1]
                score_b_z_phi = max_pL_all[:, None, :] + (Q_R - pRa)
                flat_idx = int(np.argmax(score_b_z_phi))
                val = float(score_b_z_phi.ravel()[flat_idx])
                if val > best_val:
                    b_i, z_i, phi_i = np.unravel_index(flat_idx, score_b_z_phi.shape)
                    s_i = int(b_i) + 1 + int(np.argmax(D_R[b_i + 1 :, z_i, phi_i]))
                    best_val, best_b, best_s, best_ord = val, int(b_i) + 1, s_i + 1, "s_gt_b"

        return best_val, best_b, best_s, best_ord

    def viterbi_dp(self, E_view, span_cm, pen_b=4.0, pen_s=4.0, tau=1.0):
        """Exact O(B * S) penalized max-score DP over all 5 hypotheses."""
        L = E_view * float(tau)
        B = L.shape[0]
        prefix, suffix, total = self._prefixes(L)
        p = prefix[1:B]
        q = suffix[1:B]
        step = float(span_cm) / B

        # M0: continuous
        sc_cont = float(total[self.C, :].max())

        # M1: phase_error
        sc_phase, s_phase = -np.inf, -1
        for r in range(self.k_phased):
            Ca = self.C_asym[r]
            if len(Ca) == 0:
                continue
            flip = np.arange(self.n_phi) ^ (1 << r)
            arr = p[:, Ca, :] + q[:, Ca, :][:, :, flip]
            idx = int(np.argmax(arr))
            val = float(arr.ravel()[idx]) - pen_s
            if val > sc_phase:
                s_i = int(np.unravel_index(idx, arr.shape)[0])
                sc_phase, s_phase = val, s_i + 1

        # M2: genuine_boundary
        max_pC = p[:, self.C, :].max(axis=1)
        max_pN = p[:, self.N, :].max(axis=1)
        max_qC = q[:, self.C, :].max(axis=1)
        max_qN = q[:, self.N, :].max(axis=1)
        left_arr = max_pC + max_qN
        right_arr = max_pN + max_qC
        l_idx = int(np.argmax(left_arr))
        r_idx = int(np.argmax(right_arr))
        l_val = float(left_arr.ravel()[l_idx]) - pen_b
        r_val = float(right_arr.ravel()[r_idx]) - pen_b
        if l_val >= r_val:
            sc_bound = l_val
            b_bound = int(np.unravel_index(l_idx, left_arr.shape)[0]) + 1
            side_bound = "left"
        else:
            sc_bound = r_val
            b_bound = int(np.unravel_index(r_idx, right_arr.shape)[0]) + 1
            side_bound = "right"

        # M3: combined
        vL, bL, sL, ordL = self._combined_dir_viterbi(
            prefix, suffix, self.C, self.N, self.C_asym, self.N_asym
        )
        vR, bR, sR, ordR = self._combined_dir_viterbi(
            prefix, suffix, self.N, self.C, self.N_asym, self.C_asym
        )
        if vL >= vR:
            sc_comb, b_comb, s_comb, side_comb, ord_comb = vL - pen_b - pen_s, bL, sL, "left", ordL
        else:
            sc_comb, b_comb, s_comb, side_comb, ord_comb = vR - pen_b - pen_s, bR, sR, "right", ordR

        # M4: background_subgroup (max over 4 subcases within N)
        sc_bg = float(total[self.N, :].max())
        for r in range(self.k_phased):
            Na = self.N_asym[r]
            if len(Na) == 0:
                continue
            flip = np.arange(self.n_phi) ^ (1 << r)
            sc_bg = max(sc_bg, float((p[:, Na, :] + q[:, Na, :][:, :, flip]).max()) - pen_s)
        sc_bg = max(sc_bg, float((max_pN + max_qN).max()) - pen_b)
        vNN, _, _, _ = self._combined_dir_viterbi(
            prefix, suffix, self.N, self.N, self.N_asym, self.N_asym
        )
        sc_bg = max(sc_bg, vNN - pen_b - pen_s)

        scores = np.array([sc_cont, sc_phase, sc_bound, sc_comb, sc_bg], dtype=np.float64)
        top_idx = int(np.argmax(scores))
        sorted_sc = np.sort(scores)
        lead = float(sorted_sc[-1] - sorted_sc[-2])
        full_margin = float(max(sc_cont, sc_phase) - max(sc_bound, sc_comb, sc_bg))
        return dict(
            scores=dict(zip(HYPOTHESES, [float(v) for v in scores])),
            map_class=HYPOTHESES[top_idx],
            lead=lead,
            full_margin=full_margin,
            side_bound=side_bound,
            b_bound_cm=b_bound * step,
            side_comb=side_comb,
            b_comb_cm=b_comb * step if b_comb > 0 else float("nan"),
            s_phase_cm=s_phase * step if s_phase > 0 else float("nan"),
            s_comb_cm=s_comb * step if s_comb > 0 else float("nan"),
            ord_comb=ord_comb,
        )

    # ------------------------------------------------------------------
    # Exact O(B * S) Full Unconstrained Rank-2 Factorial HMM
    # ------------------------------------------------------------------
    def _fhmm_forward(self, L, qz, qp, allow_C=True, allow_N=True, allow_jump=True, allow_flip=True):
        """Log-space forward pass returning exact unnormalized log-mass for path subset.

        Because transition probabilities are NOT renormalized when restricting
        transitions (allow_jump / allow_flip / state subsets), exact inclusion-exclusion
        across the 5 disjoint path classes preserves identical path weights.
        """
        B = L.shape[0]
        nC, nN = len(self.C), len(self.N)
        # Initial prior: 0.5 uniform over C, 0.5 uniform over N, uniform over phi
        log_init = np.full((self.n_states, self.n_phi), -np.inf, dtype=np.float64)
        if allow_C:
            log_init[self.C, :] = -math.log(2.0 * nC * self.n_phi)
        if allow_N:
            log_init[self.N, :] = -math.log(2.0 * nN * self.n_phi)

        # Log transition weights (unnormalized when restricted)
        l_stay_p = math.log(1.0 - qp)
        l_flip_p = math.log(qp) if (allow_flip and qp > 0) else -np.inf
        l_stay_z = math.log(1.0 - qz)
        # Balanced rank-2 jump: from C -> N with prob qz (uniform 1/nN);
        # from N -> C with prob qz/2 (uniform 1/nC) and N -> N with prob qz/2 (uniform 1/nN).
        # Notice staying in z inside N also gets qz/(2*nN) if allowing self-jump; to keep
        # jump strictly distinct from stay, we use stay = 1 - qz and jump C->N = qz/nN,
        # N->C = qz/(2*nC), N->N(any) = qz/(2*nN) (total outgoing from N = 1 - qz + qz = 1;
        # total outgoing from C = 1 - qz + qz = 1!).
        l_c2n = math.log(qz / nN) if (allow_jump and qz > 0) else -np.inf
        l_n2c = math.log((0.5 * qz) / nC) if (allow_jump and qz > 0) else -np.inf
        l_n2n = math.log((0.5 * qz) / nN) if (allow_jump and qz > 0) else -np.inf

        alpha = np.empty((B, self.n_states, self.n_phi), dtype=np.float64)
        cur = log_init + L[0]
        alpha[0] = cur

        for t in range(1, B):
            # Step 1: independent phase chain per phased participant (O(S * n_phi * k))
            phi_cur = cur
            for r in range(self.k_phased):
                if allow_flip and np.isfinite(l_flip_p):
                    flip = np.arange(self.n_phi) ^ (1 << r)
                    phi_cur = np.logaddexp(phi_cur + l_stay_p, phi_cur[:, flip] + l_flip_p)
                else:
                    phi_cur = phi_cur + l_stay_p

            # Step 2: rank-2 inheritance transition (O(S * n_phi))
            nxt = np.full_like(phi_cur, -np.inf)
            if allow_C:
                c_part = phi_cur[self.C, :] + l_stay_z
                if allow_N and np.isfinite(l_n2c):
                    sum_N = _lse(phi_cur[self.N, :], axis=0)  # (n_phi,)
                    c_part = np.logaddexp(c_part, sum_N[None, :] + l_n2c)
                nxt[self.C, :] = c_part
            if allow_N:
                n_part = phi_cur[self.N, :] + l_stay_z
                if allow_C and np.isfinite(l_c2n):
                    sum_C = _lse(phi_cur[self.C, :], axis=0)  # (n_phi,)
                    n_part = np.logaddexp(n_part, sum_C[None, :] + l_c2n)
                if np.isfinite(l_n2n):
                    sum_N = _lse(phi_cur[self.N, :], axis=0)
                    n_part = np.logaddexp(n_part, sum_N[None, :] + l_n2n)
                nxt[self.N, :] = n_part

            cur = nxt + L[t]
            alpha[t] = cur

        return alpha, float(_lse(cur.ravel()))

    def _fhmm_backward(self, L, qz, qp):
        """Full unconstrained log-space backward pass in O(B * S)."""
        B = L.shape[0]
        nC, nN = len(self.C), len(self.N)
        l_stay_p = math.log(1.0 - qp)
        l_flip_p = math.log(qp) if qp > 0 else -np.inf
        l_stay_z = math.log(1.0 - qz)
        l_c2n = math.log(qz / nN) if qz > 0 else -np.inf
        l_n2c = math.log((0.5 * qz) / nC) if qz > 0 else -np.inf
        l_n2n = math.log((0.5 * qz) / nN) if qz > 0 else -np.inf

        beta = np.zeros((B, self.n_states, self.n_phi), dtype=np.float64)
        for t in range(B - 2, -1, -1):
            nxt = beta[t + 1] + L[t + 1]
            # Adjoint of Step 2 (inheritance transition):
            sum_C = _lse(nxt[self.C, :], axis=0)  # (n_phi,)
            sum_N = _lse(nxt[self.N, :], axis=0)
            after_z = np.empty_like(nxt)
            after_z[self.C, :] = np.logaddexp(nxt[self.C, :] + l_stay_z, sum_N[None, :] + l_c2n)
            after_z[self.N, :] = np.logaddexp(
                np.logaddexp(nxt[self.N, :] + l_stay_z, sum_C[None, :] + l_n2c),
                sum_N[None, :] + l_n2n,
            )
            # Adjoint of Step 1 (symmetric phase transition):
            cur = after_z
            for r in range(self.k_phased):
                if np.isfinite(l_flip_p):
                    flip = np.arange(self.n_phi) ^ (1 << r)
                    cur = np.logaddexp(cur + l_stay_p, cur[:, flip] + l_flip_p)
                else:
                    cur = cur + l_stay_p
            beta[t] = cur
        return beta

    def _fhmm_forward_batch(self, L, qz, qp):
        """Batched log-space forward pass for all 6 inclusion-exclusion subsets in O(B * S).

        Batch order:
          0: full (C+N, jump, flip)
          1: bg   (N,   jump, flip)
          2: c_nf (C,   stay, noflip)
          3: c_fl (C,   stay, flip)
          4: nf   (C+N, jump, noflip)
          5: bgnf (N,   jump, noflip)
        """
        B = L.shape[0]
        nC, nN = len(self.C), len(self.N)
        allow_C = np.array([True, False, True, True, True, False])
        allow_N = np.array([True, True, False, False, True, True])
        allow_jump = np.array([True, True, False, False, True, True])
        allow_flip = np.array([True, True, False, True, False, False])

        log_init = np.full((6, self.n_states, self.n_phi), -np.inf, dtype=np.float64)
        log_init[np.ix_(np.flatnonzero(allow_C), self.C)] = -math.log(2.0 * nC * self.n_phi)
        log_init[np.ix_(np.flatnonzero(allow_N), self.N)] = -math.log(2.0 * nN * self.n_phi)

        l_stay_p = math.log(1.0 - qp)
        l_flip_p = math.log(qp) if qp > 0 else -np.inf
        l_stay_z = math.log(1.0 - qz)
        l_c2n = math.log(qz / nN) if qz > 0 else -np.inf
        l_n2c = math.log((0.5 * qz) / nC) if qz > 0 else -np.inf
        l_n2n = math.log((0.5 * qz) / nN) if qz > 0 else -np.inf

        flip_mask = allow_flip[:, None, None]
        jump_cn = (allow_C & allow_N & allow_jump)[:, None, None]
        jump_nn = (allow_N & allow_jump)[:, None, None]
        mask_C = allow_C[:, None, None]
        mask_N = allow_N[:, None, None]
        flips = [np.arange(self.n_phi) ^ (1 << r) for r in range(self.k_phased)]

        alpha0 = np.empty((B, self.n_states, self.n_phi), dtype=np.float64)
        cur = log_init + L[0][None, :, :]
        alpha0[0] = cur[0]

        for t in range(1, B):
            phi_cur = cur
            for flip in flips:
                stay = phi_cur + l_stay_p
                if np.isfinite(l_flip_p):
                    sw = phi_cur[:, :, flip] + l_flip_p
                    phi_cur = np.where(flip_mask, np.logaddexp(stay, sw), stay)
                else:
                    phi_cur = stay

            # Rank-2 inheritance transition across all 6 batch entries
            sum_C = _lse(phi_cur[:, self.C, :], axis=1)  # (6, n_phi)
            sum_N = _lse(phi_cur[:, self.N, :], axis=1)  # (6, n_phi)

            nxt = np.full_like(phi_cur, -np.inf)
            c_part = phi_cur[:, self.C, :] + l_stay_z
            if np.isfinite(l_n2c):
                c_part = np.where(jump_cn, np.logaddexp(c_part, sum_N[:, None, :] + l_n2c), c_part)
            nxt[:, self.C, :] = np.where(mask_C, c_part, -np.inf)

            n_part = phi_cur[:, self.N, :] + l_stay_z
            if np.isfinite(l_c2n):
                n_part = np.where(jump_cn, np.logaddexp(n_part, sum_C[:, None, :] + l_c2n), n_part)
            if np.isfinite(l_n2n):
                n_part = np.where(jump_nn, np.logaddexp(n_part, sum_N[:, None, :] + l_n2n), n_part)
            nxt[:, self.N, :] = np.where(mask_N, n_part, -np.inf)

            cur = nxt + L[t][None, :, :]
            alpha0[t] = cur[0]

        totals = _lse(cur.reshape(6, -1), axis=1)
        return alpha0, totals

    def fhmm(self, E_view, span_cm, rho_z=0.04, rho_phi=0.04, tau=1.0):
        """Full unconstrained Factorial HMM inference in O(B * S)."""
        L = E_view * float(tau)
        B = L.shape[0]
        dt = float(span_cm) / B
        qz = 1.0 - math.exp(-float(rho_z) * dt)
        qp = 1.0 - math.exp(-float(rho_phi) * dt)
        edges_cm = (np.arange(1, B, dtype=np.float64) / B) * float(span_cm)

        # Single batched forward pass for all 6 inclusion-exclusion path subsets
        alpha, totals = self._fhmm_forward_batch(L, qz, qp)
        log_full, log_bg, log_c_noflip, log_c_flip, log_noflip, log_bg_noflip = [float(x) for x in totals]

        # Disjoint event log-masses (strictly summing to exp(log_full))
        m_cont = log_c_noflip
        m_phase = _logsubexp(log_c_flip, log_c_noflip)
        m_bound = _logsubexp(log_noflip, np.logaddexp(log_c_noflip, log_bg_noflip))
        m_bg = log_bg
        known_other = _lse(np.array([m_cont, m_phase, m_bound, m_bg], dtype=np.float64))
        m_comb = _logsubexp(log_full, known_other)

        masses = np.array([m_cont, m_phase, m_bound, m_comb, m_bg], dtype=np.float64)
        post = np.exp(masses - _lse(masses))
        full_margin = float(_lse(masses[:2]) - _lse(masses[2:]))

        # Backward pass for per-bin sharing, orientation, and vectorized transition posteriors
        beta = self._fhmm_backward(L, qz, qp)
        gamma = np.exp(alpha + beta - log_full)  # (B, S, n_phi)
        bin_common = np.clip(gamma[:, self.C, :].sum(axis=(1, 2)), 0.0, 1.0)

        C0 = self.C_asym[0]
        if len(C0) > 0:
            col0_is_A = np.array(
                [[(self.common_side[z, 0] ^ (phi & 1)) == 0 for phi in range(self.n_phi)] for z in C0]
            )
            g_c0 = gamma[:, C0, :]
            den = g_c0.sum(axis=(1, 2))
            num = (g_c0 * col0_is_A[None, :, :]).sum(axis=(1, 2))
            bin_col0 = np.where(den > 1e-15, np.clip(num / np.where(den > 1e-15, den, 1.0), 0.0, 1.0), 0.5)
        else:
            bin_col0 = np.full(B, 0.5, dtype=np.float64)

        # Vectorized two-slice transition posteriors across all B-1 cutpoints
        l_stay_p = math.log(1.0 - qp)
        l_flip_p = math.log(qp) if qp > 0 else -np.inf
        l_stay_z = math.log(1.0 - qz)
        l_c2n = math.log(qz / len(self.N))
        l_n2c = math.log((0.5 * qz) / len(self.C))

        a_t = alpha[:-1]             # (B-1, S, n_phi)
        b_nxt = beta[1:] + L[1:]     # (B-1, S, n_phi)
        a_phi = a_t
        for r in range(self.k_phased):
            flip = np.arange(self.n_phi) ^ (1 << r)
            a_phi = np.logaddexp(a_phi + l_stay_p, a_phi[:, :, flip] + l_flip_p)

        c2n = _lse(_lse(a_phi[:, self.C, :], axis=1) + _lse(b_nxt[:, self.N, :], axis=1) + l_c2n, axis=1)
        n2c = _lse(_lse(a_phi[:, self.N, :], axis=1) + _lse(b_nxt[:, self.C, :], axis=1) + l_n2c, axis=1)
        p_b_cut = np.exp(np.logaddexp(c2n, n2c) - log_full)

        flip0 = np.arange(self.n_phi) ^ 1
        a_f0 = a_t[:, :, flip0] + l_flip_p
        for r in range(1, self.k_phased):
            fl = np.arange(self.n_phi) ^ (1 << r)
            a_f0 = np.logaddexp(a_f0 + l_stay_p, a_f0[:, :, fl] + l_flip_p)
        asym0 = self.asym[:, 0]
        same_asym = _lse((a_f0[:, asym0, :] + l_stay_z + b_nxt[:, asym0, :]).reshape(B - 1, -1), axis=1)
        c_a = self.C_asym[0]
        n_a = self.N_asym[0]
        if len(c_a) and len(n_a):
            cross_a = np.logaddexp(
                _lse(_lse(a_f0[:, c_a, :], axis=1) + _lse(b_nxt[:, n_a, :], axis=1) + l_c2n, axis=1),
                _lse(_lse(a_f0[:, n_a, :], axis=1) + _lse(b_nxt[:, c_a, :], axis=1) + l_n2c, axis=1),
            )
            p_s_cut = np.exp(np.logaddexp(same_asym, cross_a) - log_full)
        else:
            p_s_cut = np.exp(same_asym - log_full)

        return dict(
            post=dict(zip(HYPOTHESES, [float(v) for v in post])),
            map_class=HYPOTHESES[int(np.argmax(post))],
            map_prob=float(np.max(post)),
            full_margin=full_margin,
            exp_boundaries=float(p_b_cut.sum()),
            exp_switches=float(p_s_cut.sum()),
            b_any=_credible_interval(p_b_cut, edges_cm),
            s_any=_credible_interval(p_s_cut, edges_cm),
            bin_common=bin_common,
            bin_col0=bin_col0,
        )

    # ------------------------------------------------------------------
    # Explicit O(B^2 * S) cutpoint-pair enumeration (Verification & Timing)
    # ------------------------------------------------------------------
    def enum_combined(self, E_view, tau=1.0, mode="sumprod"):
        """Explicit O(B^2 * S) loop over all (b, s) pairs for M3 (`combined`).

        Used to verify exact numerical identity (< 1e-10) with O(B * S) DP
        and benchmark computational scaling across bin counts B.
        """
        L = E_view * float(tau)
        B = L.shape[0]
        K = B - 1
        prefix, suffix, _ = self._prefixes(L)
        p = prefix[1:B]
        q = suffix[1:B]

        best = -np.inf
        acc_terms = []
        valid_count = 0

        for Z_L, Z_R, ZLa_list, ZRa_list in (
            (self.C, self.N, self.C_asym, self.N_asym),
            (self.N, self.C, self.N_asym, self.C_asym),
        ):
            for r in range(self.k_phased):
                ZLa = ZLa_list[r]
                ZRa = ZRa_list[r]
                flip = np.arange(self.n_phi) ^ (1 << r)
                for b in range(K):
                    for s in range(K):
                        if s < b:
                            if len(ZLa) == 0:
                                continue
                            valid_count += self.n_phi * len(ZLa) * len(Z_R)
                            left = p[s, ZLa, :] + (p[b, ZLa, :][:, flip] - p[s, ZLa, :][:, flip])
                            right = q[b, Z_R, :][:, flip]
                            if mode == "sumprod":
                                val = _lse(_lse(left, axis=0) + _lse(right, axis=0))
                                acc_terms.append(val)
                            else:
                                val = float((left.max(axis=0) + right.max(axis=0)).max())
                                if val > best:
                                    best = val
                        elif s == b:
                            if len(ZLa) == 0 or len(ZRa) == 0:
                                continue
                            valid_count += self.n_phi * len(ZLa) * len(ZRa)
                            left = p[b, ZLa, :]
                            right = q[b, ZRa, :][:, flip]
                            if mode == "sumprod":
                                val = _lse(_lse(left, axis=0) + _lse(right, axis=0))
                                acc_terms.append(val)
                            else:
                                val = float((left.max(axis=0) + right.max(axis=0)).max())
                                if val > best:
                                    best = val
                        else:
                            if len(ZRa) == 0:
                                continue
                            valid_count += self.n_phi * len(Z_L) * len(ZRa)
                            left = p[b, Z_L, :]
                            right = (p[s, ZRa, :] - p[b, ZRa, :]) + q[s, ZRa, :][:, flip]
                            if mode == "sumprod":
                                val = _lse(_lse(left, axis=0) + _lse(right, axis=0))
                                acc_terms.append(val)
                            else:
                                val = float((left.max(axis=0) + right.max(axis=0)).max())
                                if val > best:
                                    best = val

        if mode == "sumprod":
            return float(_lse(acc_terms) - math.log(valid_count)) if valid_count else -np.inf, valid_count
        return float(best), valid_count


@lru_cache(None)
def factored_model(layout, error=0.01):
    return FactoredModel(layout, error=error)


def classify_event(post_all, post_ts, post_tv, eligible, theta_conf=0.70, theta_tv=0.10):
    """Assign 5-class event label or explicit `unresolved` with ts/tv check."""
    if not eligible:
        return "unresolved"
    best = max(HYPOTHESES, key=lambda k: post_all[k])
    if post_all[best] < theta_conf:
        return "unresolved"
    if post_ts[best] < theta_tv or post_tv[best] < theta_tv:
        return "unresolved"
    return best


def allele_metrics(y, layout, f, tv, x, truth, het, bin_col0_sp, bin_col0_fhmm, s39_fit, family=False):
    """Evaluate withheld-allele choice (P0) and hidden-P0 Brier loss."""
    partners = y[:, 1:2] if family else y[:, 1:]
    types = layout[1:2] if family else layout[1:]
    keep = het & (truth >= 0) & (y[:, 0] >= 0) & (partners >= 0).all(axis=1)
    if not np.any(keep):
        return []
    obs = partners[keep]
    t = truth[keep]
    freq = f[keep]
    xk = x[keep]
    tvk = tv[keep]

    # Convert any phased partner columns to unphased diploid dosage for hidden-P0 posterior
    obs_d = obs.copy()
    d_cols, s_cols = [], []
    for j, kind in enumerate(types):
        if kind == "P":
            obs_d[:, j] = (obs[:, j] // 2) + (obs[:, j] % 2)
            d_cols.append(j)
        elif kind == "D":
            d_cols.append(j)
        else:
            s_cols.append(j)
    reordered = obs_d[:, d_cols + s_cols]
    d_cnt = len(d_cols)
    joint = posterior(reordered, d_cnt, freq)

    # P0 observed haplotype alleles
    h0 = y[keep, 0] // 2
    h1 = y[keep, 0] % 2

    # Soft posterior allele probability from sumprod and fhmm
    B = len(bin_col0_sp)
    b_idx = np.clip(np.floor(xk * B).astype(int), 0, B - 1)
    w_sp = bin_col0_sp[b_idx]
    w_fh = bin_col0_fhmm[b_idx]
    p_sp = w_sp * h0 + (1.0 - w_sp) * h1
    p_fh = w_fh * h0 + (1.0 - w_fh) * h1
    hard_sp = np.where(w_sp >= 0.5, h0, h1) == t
    hard_fh = np.where(w_fh >= 0.5, h0, h1) == t

    # Unchanged Study 39 orientation
    if s39_fit is not None and s39_fit["side"] >= 0:
        order39 = s39_fit["side"] ^ ((s39_fit["cut"] > 0) & (xk >= s39_fit["cut"] / 8.0)).astype(int)
        ok39 = np.where(order39 == 0, h0, h1) == t
        has39 = np.ones(len(t), dtype=bool)
    else:
        ok39 = np.zeros(len(t), dtype=bool)
        has39 = np.zeros(len(t), dtype=bool)

    conf_sp = np.maximum(p_sp, 1.0 - p_sp) >= 0.90
    conf_blind = np.maximum(joint, 1.0 - joint) >= 0.90

    rows = []
    for view, mask in (("all", np.ones(len(t), dtype=bool)), ("tv", tvk)):
        n_sites = int(mask.sum())
        if n_sites == 0:
            continue
        rows.append(
            dict(
                view=view,
                sites=n_sites,
                sp_ok=int((mask & hard_sp).sum()),
                fh_ok=int((mask & hard_fh).sum()),
                s39_n=int((mask & has39).sum()),
                s39_ok=int((mask & has39 & ok39).sum()),
                sp_conf=int((mask & conf_sp).sum()),
                sp_conf_ok=int((mask & conf_sp & ((p_sp >= 0.5) == t)).sum()),
                sp_brier=round(float(np.sum((p_sp[mask] - t[mask]) ** 2)), 9),
                fh_brier=round(float(np.sum((p_fh[mask] - t[mask]) ** 2)), 9),
                blind_brier=round(float(np.sum((joint[mask] - t[mask]) ** 2)), 9),
                freq_brier=round(float(np.sum((freq[mask] - t[mask]) ** 2)), 9),
                blind_conf=int((mask & conf_blind).sum()),
                blind_conf_ok=int((mask & conf_blind & ((joint >= 0.5) == t)).sum()),
            )
        )
    return rows
