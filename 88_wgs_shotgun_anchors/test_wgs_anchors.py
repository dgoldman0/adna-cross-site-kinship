"""
test_wgs_anchors.py

Synthetic planted-truth unit tests for Study 88 Phase 0 (wgs_core + ibd_scan.c).
Tests:
  1. Structural mask (pericentromere + <0.20 cM/Mb desert exclusion)
  2. Read-level LLR physics & multi-marker error immunity vs. dense single rare SNPs
  3. Per-anchor vs. pooled scoring prevents cross-anchor error combination
  4. Exact phased IBD scanner (Python vs. C parity, single-SNP error tolerance, prefix nesting)
  5. 3-way phased local-ancestry HMM painting recovers planted mosaic tracts
  6. Transition deamination control isolates TV-only vs. TS-inclusive inflation
"""

from __future__ import annotations

import pathlib
import subprocess
import sys
import tempfile

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import wgs_core as wc


def test_structural_mask() -> None:
    g_pos = np.linspace(15_000_000, 50_000_000, 351, dtype=np.int64)
    # Normal 1.5 cM/Mb everywhere except a desert at 30-33 Mb (0.05 cM/Mb)
    g_cm = np.zeros_like(g_pos, dtype=np.float64)
    for i in range(1, len(g_pos)):
        step_mb = (g_pos[i] - g_pos[i - 1]) / 1e6
        rate = 0.05 if (30_000_000 <= g_pos[i] <= 33_000_000) else 1.5
        g_cm[i] = g_cm[i - 1] + step_mb * rate

    test_pos = np.array([16_000_000, 20_000_000, 31_500_000, 40_000_000], dtype=np.int64)
    valid = wc.structural_mask(22, test_pos, g_pos, g_cm, min_cm_per_mb=0.20)
    # 16 Mb is inside chr22 pericentromere (14.4-17.9 Mb); 31.5 Mb is in desert
    assert valid.tolist() == [False, True, False, True], f"Unexpected mask: {valid}"


def test_multimarker_error_immunity_and_1240k_pinhole() -> None:
    rng = np.random.default_rng(101)
    n_blocks = 80
    sites_per_blk = 25  # dense WGS (~25 rare TVs per 0.5 cM block)
    n_sites = n_blocks * sites_per_blk
    site_block = np.repeat(np.arange(n_blocks, dtype=np.int32), sites_per_blk)
    is_1240k = np.zeros(n_sites, dtype=bool)
    is_1240k[::12] = True  # ~2 sites per block on 1240K

    # 1 anchor carries all sites on hap 0
    anc_car = np.ones((1, n_sites), dtype=np.uint8)
    p_bg = np.full(n_sites, 0.001, dtype=np.float64)

    # 40 targets: each shares blocks 0..7 (10% of genome) heterozygously; 40 pure controls
    n_t, n_c = 40, 40
    dos_t = np.zeros((n_t, n_sites), dtype=np.uint8)
    pos_mask = np.zeros((n_t, n_blocks), dtype=bool)
    for i in range(n_t):
        blks = rng.choice(n_blocks, size=8, replace=False)
        pos_mask[i, blks] = True
        for b in blks:
            dos_t[i, b * sites_per_blk : (b + 1) * sites_per_blk] = 1
    dos_c = np.zeros((n_c, n_sites), dtype=np.uint8)
    neg_mask = np.ones((n_c, n_blocks), dtype=bool)

    dos_all = np.vstack([dos_t, dos_c])
    alt, tot = wc.simulate_reads(dos_all, depth=0.25, noise_mode="err_1.0%", seed=202)
    llr = wc.site_llr_matrix(alt, tot, p_bg, is_modern_diploid=False, e0=0.005)
    hit = (alt >= 1).astype(np.uint8)

    wgs_blk = wc.score_anchor_blocks(llr, hit, site_block, anc_car, n_blocks, min_block_sites=3, min_hits=2)
    wgs_snp = wc.score_single_site_max_per_block(llr, hit, site_block, np.ones(n_sites, dtype=bool), n_blocks)
    cap_blk = wc.score_anchor_blocks(
        llr[:, is_1240k], hit[:, is_1240k], site_block[is_1240k], anc_car[:, is_1240k],
        n_blocks, min_block_sites=2, min_hits=2,
    )

    rec_wgs, _, _ = wc.recall_at_fdr(wgs_blk[:n_t][pos_mask], wgs_blk[n_t:][neg_mask], max_fdr=0.05)
    rec_snp, _, _ = wc.recall_at_fdr(wgs_snp[:n_t][pos_mask], wgs_snp[n_t:][neg_mask], max_fdr=0.05)
    rec_cap, _, _ = wc.recall_at_fdr(cap_blk[:n_t][pos_mask], cap_blk[n_t:][neg_mask], max_fdr=0.05)

    assert rec_wgs > 0.65, f"WGS block recall too low: {rec_wgs}"
    assert rec_wgs > rec_snp + 0.40, f"WGS block should crush single SNP at 1% err: {rec_wgs} vs {rec_snp}"
    assert rec_wgs > rec_cap + 0.40, f"WGS block should crush 1240K pinhole: {rec_wgs} vs {rec_cap}"


def test_per_anchor_blocks_cross_anchor_noise() -> None:
    """Two false hits on DIFFERENT anchors must NOT trigger Hard2 in per-anchor scoring."""
    n_blocks = 1
    n_sites = 8
    site_block = np.zeros(n_sites, dtype=np.int32)
    # Anchor 0 carries sites 0..3; Anchor 1 carries sites 4..7 (disjoint)
    anc_car = np.array(
        [[1, 1, 1, 1, 0, 0, 0, 0], [0, 0, 0, 0, 1, 1, 1, 1]],
        dtype=np.uint8,
    )
    pool_car = np.ones((1, n_sites), dtype=np.uint8)
    # Sample 0 has one noise hit on anchor 0 (site 0) and one on anchor 1 (site 4)
    # Sample 1 has two real hits on anchor 0 (sites 0, 1)
    llr = np.zeros((2, n_sites), dtype=np.float32)
    hit = np.zeros((2, n_sites), dtype=np.uint8)
    llr[0, [0, 4]] = 4.5
    hit[0, [0, 4]] = 1
    llr[1, [0, 1]] = 4.5
    hit[1, [0, 1]] = 1

    per_anc = wc.score_anchor_blocks(llr, hit, site_block, anc_car, n_blocks, min_block_sites=3, min_hits=2)
    pooled = wc.score_anchor_blocks(llr, hit, site_block, pool_car, n_blocks, min_block_sites=3, min_hits=2)

    assert per_anc[0, 0] == 0.0, f"Cross-anchor noise should be rejected, got {per_anc[0, 0]}"
    assert per_anc[1, 0] > 8.0, f"Same-anchor double hit should fire, got {per_anc[1, 0]}"
    assert pooled[0, 0] > 8.0, "Pooled union should trigger on cross-anchor hits (demonstrating why per-anchor wins)"


def test_phased_ibd_c_and_python_parity() -> None:
    rng = np.random.default_rng(303)
    n_snps = 2000
    cm = np.linspace(0.0, 10.0, n_snps, dtype=np.float32)
    n_blocks = 20
    snp_block = np.clip((cm / 0.5).astype(np.int32), 0, n_blocks - 1)

    # 4 anchors (8 haps), 3 targets (6 haps)
    anc_u8 = rng.integers(0, 2, size=(8, n_snps), dtype=np.uint8)
    tgt_u8 = rng.integers(0, 2, size=(6, n_snps), dtype=np.uint8)
    # Plant a 2.0 cM IBD segment from anchor 0 hap 0 into target 0 hap 1 (SNPs 400..800), with 1 isolated error at 600
    tgt_u8[1, 400:801] = anc_u8[0, 400:801]
    tgt_u8[1, 600] ^= 1
    # Plant a 1.0 cM IBD segment from anchor 3 (hap 6) into target 1 hap 0 (SNPs 1200..1400)
    tgt_u8[2, 1200:1401] = anc_u8[6, 1200:1401]

    def pack_u64(arr: np.ndarray) -> np.ndarray:
        n_h, n_s = arr.shape
        n_w = (n_s + 63) // 64
        out = np.zeros((n_h, n_w), dtype=np.uint64)
        for w in range(n_w):
            s0 = w * 64
            s1 = min(n_s, s0 + 64)
            shifts = np.uint64(1) << np.arange(s1 - s0, dtype=np.uint64)
            out[:, w] = (arr[:, s0:s1].astype(np.uint64) * shifts[None, :]).sum(axis=1, dtype=np.uint64)
        return out

    anc_u64 = pack_u64(anc_u8)
    tgt_u64 = pack_u64(tgt_u8)
    k_list = [1, 2, 4]

    py_res = wc.scan_phased_ibd_python(anc_u64, tgt_u64, n_snps, cm, snp_block, n_blocks, k_list)
    # Verify planted segments
    assert py_res[0, 0, 5] >= 1.95, f"Expected ~2.0 cM IBD at K=1, got {py_res[0, 0, 5]}"
    assert py_res[0, 1, 13] == 0.0, "Anchor 3 should not appear at K=1"
    assert py_res[2, 1, 13] >= 0.95, f"Anchor 3 should appear at K=4, got {py_res[2, 1, 13]}"
    assert float(py_res[2, 2].max()) == 0.0, "Unrelated target 2 should have 0 IBD"

    # Compile ibd_scan.c in tmpdir and verify exact float parity with Python
    c_src = pathlib.Path(__file__).resolve().parent / "ibd_scan.c"
    with tempfile.TemporaryDirectory() as td:
        so = pathlib.Path(td) / "libibd_scan.so"
        subprocess.run(
            ["gcc", "-O3", "-shared", "-fPIC", str(c_src), "-o", str(so)],
            check=True,
        )
        c_res = wc.scan_phased_ibd(anc_u64, tgt_u64, n_snps, cm, snp_block, n_blocks, k_list, lib_path=so)
        assert np.allclose(py_res, c_res, atol=1e-5), f"C vs Python IBD mismatch: max={np.abs(py_res - c_res).max()}"


def test_local_ancestry_hmm_painting() -> None:
    rng = np.random.default_rng(404)
    n_snps = 1200
    cm = np.linspace(0.0, 20.0, n_snps, dtype=np.float64)
    valid = np.ones(n_snps, dtype=bool)
    # Create 3 distinct reference populations (20 haps each) + 2 targets (4 haps)
    # Pop 0 (AMR) high alt in odd, Pop 1 (EUR) high alt in even, Pop 2 (AFR) intermediate
    f0 = rng.uniform(0.65, 0.90, size=n_snps)
    f1 = rng.uniform(0.05, 0.25, size=n_snps)
    f2 = rng.uniform(0.30, 0.60, size=n_snps)
    ref0 = (rng.random((20, n_snps)) < f0[None, :]).astype(np.uint8)
    ref1 = (rng.random((20, n_snps)) < f1[None, :]).astype(np.uint8)
    ref2 = (rng.random((20, n_snps)) < f2[None, :]).astype(np.uint8)
    # Target 0: hap0 pure EUR, hap1 AMR on [5.0, 12.0] cM else EUR
    t0_h0 = (rng.random(n_snps) < f1).astype(np.uint8)
    t0_h1 = (rng.random(n_snps) < np.where((cm >= 5.0) & (cm <= 12.0), f0, f1)).astype(np.uint8)
    # Target 1: pure EUR
    t1_h0 = (rng.random(n_snps) < f1).astype(np.uint8)
    t1_h1 = (rng.random(n_snps) < f1).astype(np.uint8)

    all_haps = np.vstack([ref0, ref1, ref2, t0_h0, t0_h1, t1_h0, t1_h1])  # [64, n_snps]
    # Pack [n_snps, 8] bytes
    n_h = all_haps.shape[0]
    n_bytes = (n_h + 7) // 8
    bits = np.zeros((n_snps, n_bytes), dtype=np.uint8)
    for h in range(n_h):
        bits[:, h >> 3] |= (all_haps[h] << (h & 7)).astype(np.uint8)

    p_any, p_mean = wc.paint_local_ancestry_3way(
        bits, cm, valid,
        [np.arange(0, 20), np.arange(20, 40), np.arange(40, 60)],
        np.arange(60, 64),
        n_blocks=40, block_cm=0.50, cm_min=0.0,
    )
    # Blocks 11..22 correspond to 5.5..11.5 cM (interior of planted AMR tract)
    assert float(p_any[0, 11:23].mean()) > 0.90, f"Planted AMR tract missed: {p_any[0, 11:23].mean()}"
    assert float(p_any[0, :8].mean()) < 0.05, f"EUR flank false AMR: {p_any[0, :8].mean()}"
    assert float(p_any[1].mean()) < 0.02, f"Pure EUR control false AMR: {p_any[1].mean()}"
    assert 0.14 <= float(p_mean[0]) <= 0.22, f"Expected ~0.175 autosomal AMR mean, got {p_mean[0]}"


def test_transition_deamination_isolation() -> None:
    n_blocks = 40
    m = 15
    n_sites = n_blocks * m
    site_block = np.repeat(np.arange(n_blocks, dtype=np.int32), m)
    anc_car = np.ones((1, n_sites), dtype=np.uint8)
    p_bg = np.full(n_sites, 0.001, dtype=np.float64)
    # Pure negative controls (0 dosage everywhere)
    dos_ctrl = np.zeros((30, n_sites), dtype=np.uint8)
    # TV-only has zero deamination-susceptible sites; TS-inclusive has all sites susceptible
    alt_tv, tot_tv = wc.simulate_reads(
        dos_ctrl, depth=0.5, noise_mode="deam_5%", seed=505,
        deam_site_mask=np.zeros(n_sites, dtype=bool),
    )
    alt_ts, tot_ts = wc.simulate_reads(
        dos_ctrl, depth=0.5, noise_mode="deam_5%", seed=505,
        deam_site_mask=np.ones(n_sites, dtype=bool),
    )
    llr_tv = wc.site_llr_matrix(alt_tv, tot_tv, p_bg, is_modern_diploid=False)
    llr_ts = wc.site_llr_matrix(alt_ts, tot_ts, p_bg, is_modern_diploid=False)
    s_tv = wc.score_anchor_blocks(llr_tv, (alt_tv >= 1).astype(np.uint8), site_block, anc_car, n_blocks, 3, 2)
    s_ts = wc.score_anchor_blocks(llr_ts, (alt_ts >= 1).astype(np.uint8), site_block, anc_car, n_blocks, 3, 2)
    assert float((s_tv > 0).mean()) == 0.0, f"TV-only should have 0 deamination FP, got {(s_tv > 0).mean()}"
    assert float((s_ts > 0).mean()) > 0.02, f"TS-inclusive should show deamination inflation, got {(s_ts > 0).mean()}"


def main() -> None:
    tests = [
        test_structural_mask,
        test_multimarker_error_immunity_and_1240k_pinhole,
        test_per_anchor_blocks_cross_anchor_noise,
        test_phased_ibd_c_and_python_parity,
        test_local_ancestry_hmm_painting,
        test_transition_deamination_isolation,
    ]
    for fn in tests:
        fn()
        print(f"PASS {fn.__name__}")
    print(f"ALL {len(tests)}/{len(tests)} UNIT TESTS PASSED")


if __name__ == "__main__":
    main()
