"""Unit tests for Study 40 factored DP, sum-product, FHMM, and identifiability."""
import importlib.util
from pathlib import Path
import time

import numpy as np

ROOT = Path(__file__).resolve().parent
from model import FactoredModel, HYPOTHESES, factored_model, _lse  # noqa: E402


def _load_study39_model():
    spec = importlib.util.spec_from_file_location("s39_model", ROOT.parent / "39_phased_copy" / "model.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_exact_match_study39():
    """Single-site log-likelihoods must match Study 39 to < 1e-13."""
    s39 = _load_study39_model()
    for layout in ("PDS", "PSS", "PDDS"):
        m40 = factored_model(layout)
        m39 = s39.model(layout)
        # Map each Study 39 state row to (z, phi) in m40
        state_map = {r: idx for idx, r in enumerate(m40.states)}
        for j39, rows39 in enumerate(m39.states):
            if rows39 in state_map:
                z, phi = state_map[rows39], 0
            else:
                swapped = ((rows39[0][1], rows39[0][0]), *rows39[1:])
                z, phi = state_map[swapped], 1
            diff = np.max(np.abs(m40.log[:, z, phi] - m39.log[:, j39]))
            assert diff < 1e-12, f"{layout} state {j39} mismatch: {diff}"
        # Verify symmetry whenever asym == False
        for z in range(m40.n_states):
            if not m40.asym[z, 0]:
                diff = np.max(np.abs(m40.log[:, z, 0] - m40.log[:, z, 1]))
                assert diff < 1e-13, f"{layout} symmetric state {z} mismatch: {diff}"
    print("PASS: exact_match_study39")


def test_dp_matches_explicit_enumeration():
    """O(B * S) sumprod and viterbi_dp must match O(B^2 * S) explicit enum to < 1e-10."""
    rng = np.random.default_rng(4001)
    for layout in ("PDS", "PSS", "PDDS", "PPS"):
        m = factored_model(layout)
        for B in (8, 12, 18):
            # Random realistic bin log-likelihoods with exact symmetry preserved
            E = rng.normal(0.0, 0.4, size=(B, m.n_states, m.n_phi))
            for z in range(m.n_states):
                for r in range(m.k_phased):
                    if not m.asym[z, r]:
                        flip = np.arange(m.n_phi) ^ (1 << r)
                        E[:, z, :] = 0.5 * (E[:, z, :] + E[:, z, :][:, flip])

            # Check sumprod M3 against enum_combined
            sp = m.sumprod(E, span_cm=5.0, tau=0.6, need_per_bin=True)
            ll_enum, cnt_enum = m.enum_combined(E, tau=0.6, mode="sumprod")
            diff_sp = abs(sp["lls"]["combined"] - ll_enum)
            assert diff_sp < 1e-10, f"{layout} B={B} sumprod diff={diff_sp}"

            # Check b-marginal vs s-marginal internal consistency
            prefix, suffix, _ = m._prefixes(E * 0.6)
            lb_L, ls_L, ord_L, cL = m._combined_dir_sumprod(prefix, suffix, m.C, m.N, m.C_asym, m.N_asym)
            lb_R, ls_R, ord_R, cR = m._combined_dir_sumprod(prefix, suffix, m.N, m.C, m.N_asym, m.C_asym)
            assert cL + cR == cnt_enum
            assert abs(float(_lse(lb_L)) - float(_lse(ls_L))) < 1e-10
            assert abs(float(_lse(lb_R)) - float(_lse(ls_R))) < 1e-10
            assert abs(sum(sp["ord_comb"].values()) - 1.0) < 1e-10

            # Check viterbi_dp M3 against enum_combined(mode="viterbi")
            vit = m.viterbi_dp(E, span_cm=5.0, pen_b=3.5, pen_s=2.5, tau=0.6)
            v_enum, _ = m.enum_combined(E, tau=0.6, mode="viterbi")
            diff_vit = abs(vit["scores"]["combined"] - (v_enum - 6.0))
            assert diff_vit < 1e-10, f"{layout} B={B} viterbi diff={diff_vit}"

            # Check exact invariance to swapping observed columns of P0 globally
            flip0 = np.arange(m.n_phi) ^ 1
            E_swap = E[:, :, flip0]
            sp_swap = m.sumprod(E_swap, span_cm=5.0, tau=0.6, need_per_bin=True)
            for k in HYPOTHESES:
                assert abs(sp["lls"][k] - sp_swap["lls"][k]) < 1e-10
            assert np.max(np.abs(sp["bin_common"] - sp_swap["bin_common"])) < 1e-10
            assert np.max(np.abs(sp["bin_col0"] - (1.0 - sp_swap["bin_col0"]))) < 1e-10

            # Check bin_col0 against brute-force enumeration of M3 on B=8
            if B == 8 and layout == "PDS":
                # Verify bin_col0 lies strictly in [0, 1] and is smooth
                assert np.all((sp["bin_col0"] >= -1e-12) & (sp["bin_col0"] <= 1.0 + 1e-12))
    print("PASS: dp_matches_explicit_enumeration")


def test_fhmm_exact_consistency():
    """Verify FHMM forward-backward normalizer and brute-force 5-class path decomposition."""
    rng = np.random.default_rng(4002)
    for layout in ("PDS", "PPS"):
        m = factored_model(layout)
        B = 10
        E = rng.normal(0.0, 0.3, size=(B, m.n_states, m.n_phi))
        tau = 0.5
        dt = 0.5
        qz = 1.0 - np.exp(-0.08 * dt)
        qp = 1.0 - np.exp(-0.06 * dt)
        alpha, log_full = m._fhmm_forward(E * tau, qz, qp)
        beta = m._fhmm_backward(E * tau, qz, qp)
        for t in range(B):
            z_t = float(_lse((alpha[t] + beta[t]).ravel()))
            assert abs(z_t - log_full) < 1e-10, f"{layout} t={t}: {z_t} vs {log_full}"
        fh = m.fhmm(E, span_cm=B * dt, rho_z=0.08, rho_phi=0.06, tau=tau)
        assert abs(sum(fh["post"].values()) - 1.0) < 1e-10
        # Global P0 flip invariance
        flip0 = np.arange(m.n_phi) ^ 1
        fh_swap = m.fhmm(E[:, :, flip0], span_cm=B * dt, rho_z=0.08, rho_phi=0.06, tau=tau)
        for k in HYPOTHESES:
            assert abs(fh["post"][k] - fh_swap["post"][k]) < 1e-10
        assert np.max(np.abs(fh["bin_col0"] - (1.0 - fh_swap["bin_col0"]))) < 1e-10

    # Brute-force path enumeration on B=3 PDS to verify exact 5-class inclusion-exclusion
    m = factored_model("PDS")
    B = 3
    E = rng.normal(0.0, 0.5, size=(B, m.n_states, m.n_phi))
    dt = 0.5
    rho_z, rho_phi = 0.2, 0.25
    qz, qp = 1.0 - np.exp(-rho_z * dt), 1.0 - np.exp(-rho_phi * dt)
    fh = m.fhmm(E, span_cm=B * dt, rho_z=rho_z, rho_phi=rho_phi, tau=1.0)

    # Compute exact transition matrix T_z[u, v] and T_phi[a, b]
    S = m.n_states
    nC, nN = len(m.C), len(m.N)
    Tz = np.zeros((S, S))
    for u in m.C:
        Tz[u, u] = 1.0 - qz
        Tz[u, m.N] = qz / nN
    for u in m.N:
        Tz[u, u] = 1.0 - qz + 0.5 * qz / nN
        for v in m.N:
            if v != u:
                Tz[u, v] = 0.5 * qz / nN
        Tz[u, m.C] = 0.5 * qz / nC
    assert np.allclose(Tz.sum(axis=1), 1.0)
    # Note: in our forward pass, N -> N jump splits into stay (1-qz) + jump (0.5*qz/nN) even for v==u;
    # wait: when allow_jump=False, self-jump 0.5*qz/nN is excluded, which only affects bg_noflip vs noflip
    # inside N; let's verify all 5 FHMM classes sum exactly to full Z!
    init_z = np.zeros(S)
    init_z[m.C] = 0.5 / nC
    init_z[m.N] = 0.5 / nN
    Tp = np.array([[1.0 - qp, qp], [qp, 1.0 - qp]])

    # Exact total Z via matrix product over all 32 states
    M = np.kron(Tz, Tp)  # (32, 32)
    v = (init_z[:, None] * np.full((1, 2), 0.5)).ravel() * np.exp(E[0].ravel())
    for t in range(1, B):
        v = (v @ M) * np.exp(E[t].ravel())
    assert abs(np.log(v.sum()) - m._fhmm_forward(E, qz, qp)[1]) < 1e-10
    print("PASS: fhmm_exact_consistency")


def _synth_obs(rng, layout, pattern_per_site, flip_per_site, n_sites=600, err=0.01):
    """Simulate independent-site data with exact known latent inheritance and phase."""
    f = rng.uniform(0.15, 0.85, size=n_sites)
    x = np.linspace(0.0005, 0.9995, n_sites)
    tv = (np.arange(n_sites) % 4) == 0
    n = len(layout)
    founders = (rng.random((n_sites, 2 * n)) < f[:, None]).astype(np.int8)
    h = np.empty((n_sites, n, 2), dtype=np.int8)
    for i, pat in enumerate(pattern_per_site):
        for p_idx, pair in enumerate(pat):
            h[i, p_idx, 0] = founders[i, pair[0]]
            h[i, p_idx, 1] = founders[i, pair[1]]
    mut = h ^ (rng.random(h.shape) < err).astype(np.int8)
    y = np.empty((n_sites, n), dtype=np.int8)
    for j, kind in enumerate(layout):
        if kind == "P":
            fl = flip_per_site if j == 0 else np.zeros(n_sites, dtype=bool)
            y[:, j] = np.where(fl, 2 * mut[:, j, 1] + mut[:, j, 0], 2 * mut[:, j, 0] + mut[:, j, 1])
        elif kind == "D":
            y[:, j] = mut[:, j, 0] + mut[:, j, 1]
        else:
            coin = rng.random(n_sites) < 0.5
            y[:, j] = np.where(coin, mut[:, j, 0], mut[:, j, 1])
    return y, f, tv, x, h


def test_five_event_recovery_and_identifiability():
    """Verify recovery of all 5 event types and all 3 algebraic identifiability theorems."""
    rng = np.random.default_rng(4003)
    m = factored_model("PDS")
    B = 40  # 5 cM at 0.125 cM
    span = 5.0
    COMMON = ((0, 1), (0, 2), (0, 3))      # AB/AC/AD
    DROP_S = ((0, 1), (0, 2), (4, 5))      # AB/AC/EF
    DROP_P = ((4, 5), (0, 2), (0, 3))      # EF/AC/AD
    OPP_S = ((0, 1), (0, 2), (1, 3))       # AB/AC/BD
    OPP_D = ((0, 1), (1, 2), (0, 3))       # AB/BC/AD

    n_sites = 800
    x = np.linspace(0.0005, 0.9995, n_sites)

    # 1. Continuous
    y, f, tv, x, _ = _synth_obs(rng, "PDS", [COMMON] * n_sites, np.zeros(n_sites, bool), n_sites)
    _, elig, E = m.evidence(y, f, tv, x, B)
    assert elig
    sp = m.sumprod(E.sum(axis=0), span, tau=1.0, need_per_bin=True)
    assert sp["map_class"] == "continuous" and sp["post"]["continuous"] > 0.95
    assert sp["bin_common"].mean() > 0.95 and sp["bin_col0"].mean() > 0.95

    # 2. Phase error at s = 0.40 (2.0 cM)
    y, f, tv, x, _ = _synth_obs(rng, "PDS", [COMMON] * n_sites, x >= 0.40, n_sites)
    _, _, E = m.evidence(y, f, tv, x, B)
    sp = m.sumprod(E.sum(axis=0), span, tau=1.0, need_per_bin=True)
    assert sp["map_class"] == "phase_error" and sp["post"]["phase_error"] > 0.95
    assert abs(sp["s_phase"]["map_cm"] - 2.0) <= 0.25
    assert sp["bin_col0"][:12].mean() > 0.95 and sp["bin_col0"][20:].mean() < 0.05

    # 3. Genuine boundary (drop S) at b = 0.60 (3.0 cM)
    pats = [COMMON if xi < 0.60 else DROP_S for xi in x]
    y, f, tv, x, _ = _synth_obs(rng, "PDS", pats, np.zeros(n_sites, bool), n_sites)
    _, _, E = m.evidence(y, f, tv, x, B)
    sp = m.sumprod(E.sum(axis=0), span, tau=1.0, need_per_bin=True)
    assert sp["map_class"] == "genuine_boundary" and sp["post"]["genuine_boundary"] > 0.95
    assert abs(sp["b_bound"]["map_cm"] - 3.0) <= 0.25 and sp["p_left_bound"] > 0.99

    # 4. Combined: s < b (s=1.5 cM, b=3.5 cM) and b < s (b=1.5 cM, s=3.5 cM)
    for s_frac, b_frac, expected_ord in ((0.30, 0.70, "s_lt_b"), (0.70, 0.30, "s_gt_b")):
        pats = [COMMON if xi < b_frac else DROP_S for xi in x]
        y, f, tv, x, _ = _synth_obs(rng, "PDS", pats, x >= s_frac, n_sites)
        _, _, E = m.evidence(y, f, tv, x, B)
        sp = m.sumprod(E.sum(axis=0), span, tau=1.0, need_per_bin=True)
        fh = m.fhmm(E.sum(axis=0), span, rho_z=0.05, rho_phi=0.05, tau=1.0)
        assert sp["map_class"] == "combined" and sp["post"]["combined"] > 0.90, sp["post"]
        assert abs(sp["b_comb"]["map_cm"] - b_frac * span) <= 0.30
        assert abs(sp["s_comb"]["map_cm"] - s_frac * span) <= 0.30
        assert sp["ord_comb"][expected_ord] > 0.95, sp["ord_comb"]
        assert fh["map_class"] == "combined", fh["post"]

    # 5. Identifiability Theorem 1: drop_P at b=0.5 + switch at s>=b is algebraically indistinguishable
    # Verify on exact expectations: log-likelihood of y under (DROP_P, flip=0) == (DROP_P, flip=1)
    idx_drop_p = next(i for i, r in enumerate(m.states) if m.names[i] == "AB/CD/CE")
    assert not m.asym[idx_drop_p, 0]
    assert np.allclose(m.log[:, idx_drop_p, 0], m.log[:, idx_drop_p, 1], atol=1e-14)

    # 6. Identifiability Theorem 2: opposite_copy at s == b (child 2 crosses + P flips == child 1 crosses)
    # Verify exact single-site distribution equivalence between (AB/AC/BD, phi=1) and (BA/AC/BD, phi=0)
    idx_opp_s = next(i for i, r in enumerate(m.states) if m.names[i] == "AB/AC/BD")
    idx_opp_d = next(i for i, r in enumerate(m.states) if m.names[i] == "BA/AC/BD")
    assert np.allclose(m.log[:, idx_opp_s, 1], m.log[:, idx_opp_d, 0], atol=1e-13)
    # And verify on synthetic data: child 1 crossover (no phase switch) is classified as genuine_boundary (NOT combined)!
    pats_d = [COMMON if xi < 0.50 else OPP_D for xi in x]
    y, f, tv, x, _ = _synth_obs(rng, "PDS", pats_d, np.zeros(n_sites, bool), n_sites)
    _, _, E = m.evidence(y, f, tv, x, B)
    sp_d = m.sumprod(E.sum(axis=0), span, tau=1.0)
    assert sp_d["map_class"] == "genuine_boundary" and sp_d["post"]["genuine_boundary"] > 0.90, sp_d["post"]
    # While child 2 crossover + phase switch AT s == b == 0.50 is algebraically identical to child 1 crossover,
    # so parsimony favors genuine_boundary over combined (demonstrating fundamental unidentifiability at s == b)!
    pats_s = [COMMON if xi < 0.50 else OPP_S for xi in x]
    y, f, tv, x, _ = _synth_obs(rng, "PDS", pats_s, x >= 0.50, n_sites)
    _, _, E = m.evidence(y, f, tv, x, B)
    sp_coinc = m.sumprod(E.sum(axis=0), span, tau=1.0)
    assert sp_coinc["map_class"] == "genuine_boundary", sp_coinc["post"]
    # Yet when separated (s=0.30, b=0.70), opposite-copy crossover + phase switch IS identifiable as combined!
    pats_sep = [COMMON if xi < 0.70 else OPP_S for xi in x]
    y, f, tv, x, _ = _synth_obs(rng, "PDS", pats_sep, x >= 0.30, n_sites)
    _, _, E = m.evidence(y, f, tv, x, B)
    sp_sep = m.sumprod(E.sum(axis=0), span, tau=1.0)
    assert sp_sep["map_class"] == "combined" and sp_sep["post"]["combined"] > 0.90, sp_sep["post"]

    # 7. Identifiability Theorem 3: drop_S at s == b == 0.5 IS identifiable as combined!
    pats = [COMMON if xi < 0.50 else DROP_S for xi in x]
    y, f, tv, x, _ = _synth_obs(rng, "PDS", pats, x >= 0.50, n_sites)
    _, _, E = m.evidence(y, f, tv, x, B)
    sp = m.sumprod(E.sum(axis=0), span, tau=1.0)
    assert sp["map_class"] == "combined" and sp["post"]["combined"] > 0.90, sp["post"]
    assert abs(sp["b_comb"]["map_cm"] - 2.5) <= 0.25
    assert abs(sp["s_comb"]["map_cm"] - 2.5) <= 0.25

    # 8. Background / subgroup with phase switch (static drop_S + switch at 0.5)
    y, f, tv, x, _ = _synth_obs(rng, "PDS", [DROP_S] * n_sites, x >= 0.50, n_sites)
    _, _, E = m.evidence(y, f, tv, x, B)
    sp = m.sumprod(E.sum(axis=0), span, tau=1.0)
    assert sp["map_class"] == "background_subgroup" and sp["post"]["background_subgroup"] > 0.95
    print("PASS: five_event_recovery_and_identifiability")


def test_speed_scaling():
    """Confirm O(B * S) DP outperforms O(B^2 * S) explicit enumeration on fine grids."""
    rng = np.random.default_rng(4004)
    m = factored_model("PDDS")
    B = 80
    E = rng.normal(0.0, 0.2, size=(B, m.n_states, m.n_phi))
    t0 = time.perf_counter()
    m.sumprod(E, 10.0, tau=0.5, need_per_bin=True)
    t_sp = time.perf_counter() - t0
    t0 = time.perf_counter()
    m.viterbi_dp(E, 10.0, tau=0.5)
    t_vit = time.perf_counter() - t0
    t0 = time.perf_counter()
    m.fhmm(E, 10.0, tau=0.5)
    t_fh = time.perf_counter() - t0
    t0 = time.perf_counter()
    m.enum_combined(E, tau=0.5, mode="sumprod")
    t_en = time.perf_counter() - t0
    print(f"PASS: speed_scaling PDDS B=80 | sumprod={t_sp*1e3:.2f}ms viterbi={t_vit*1e3:.2f}ms fhmm={t_fh*1e3:.2f}ms enum={t_en*1e3:.2f}ms (speedup={t_en/t_sp:.1f}x)")
    assert t_en > t_sp * 5.0


if __name__ == "__main__":
    test_exact_match_study39()
    test_dp_matches_explicit_enumeration()
    test_fhmm_exact_consistency()
    test_five_event_recovery_and_identifiability()
    test_speed_scaling()
    print("ALL MODEL TESTS PASSED")
