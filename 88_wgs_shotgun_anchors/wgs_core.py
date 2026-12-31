"""
wgs_core.py

Core statistical, simulation, and ground-truth utilities for Study 88 Phase 0:
  - GRCh37 structural + recombination-desert masking (chr19-22)
  - Binary CSR & bitpacked scaffold readers (from extract_wgs_chr)
  - Exact phased IBD scanning (via libibd_scan.so with pure-Python fallback)
  - 3-way phased local-ancestry HMM painting (PEL / IBS / YRI disjoint paint_ref)
  - Deterministic read-level shotgun simulation (clean, err_0.5%, err_1.0%, batch_0.5%, deam_5%)
  - Exact site & per-anchor / pooled / shared2 multi-marker read-LLR scorers
  - Locus AUPRC, calibrated <= 5% FDR recall, person AUC / TPR@5%FPR, and paired bootstrap CIs
"""

from __future__ import annotations

import ctypes
import gzip
import hashlib
import math
import pathlib
from typing import Any

import numpy as np

# GRCh37 pericentromeric + centromere-gap exclusion windows (bp, inclusive)
PERICENTROMERIC_GRCH37 = {
    19: (24_400_000, 28_700_000),
    20: (26_100_000, 29_900_000),
    21: (10_900_000, 14_300_000),
    22: (14_400_000, 17_900_000),
}

RARE_META_DTYPE = np.dtype(
    [
        ("pos", "<i4"),
        ("ref_b", "u1"),
        ("alt_b", "u1"),
        ("flags", "u1"),
        ("pad", "u1"),
        ("csr_start", "<u4"),
        ("csr_len", "<u4"),
    ]
)

COMMON_META_DTYPE = np.dtype(
    [
        ("pos", "<i4"),
        ("ref_b", "u1"),
        ("alt_b", "u1"),
        ("flags", "u1"),
        ("pad", "u1"),
        ("ac_sub", "<u4"),
    ]
)


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_gmap(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray]:
    """Load GRCh37 genetic map (pos, cM) from .gmap.gz."""
    pos_list: list[int] = []
    cm_list: list[float] = []
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as f:
        hdr = next(f)
        _ = hdr
        for line in f:
            parts = line.split()
            if len(parts) >= 3:
                pos_list.append(int(parts[0]))
                cm_list.append(float(parts[2]))
    pos = np.asarray(pos_list, dtype=np.int64)
    cm = np.asarray(cm_list, dtype=np.float64)
    return pos, cm


def interpolate_cm(pos: np.ndarray, g_pos: np.ndarray, g_cm: np.ndarray) -> np.ndarray:
    """Linearly interpolate genetic position (cM) for bp coordinates."""
    return np.interp(pos.astype(np.float64), g_pos.astype(np.float64), g_cm)


def structural_mask(
    chrom: int,
    pos: np.ndarray,
    g_pos: np.ndarray,
    g_cm: np.ndarray,
    min_cm_per_mb: float = 0.20,
) -> np.ndarray:
    """Return boolean mask of VALID (unmasked) positions: outside pericentromere and >=0.20 cM/Mb."""
    valid = np.ones(len(pos), dtype=bool)
    if chrom in PERICENTROMERIC_GRCH37:
        lo, hi = PERICENTROMERIC_GRCH37[chrom]
        valid &= ~((pos >= lo) & (pos <= hi))
    # Local 1 Mb recombination rate (+/- 500 kb)
    p_lo = np.maximum(pos - 500_000, g_pos[0])
    p_hi = np.minimum(pos + 500_000, g_pos[-1])
    cm_lo = np.interp(p_lo.astype(np.float64), g_pos.astype(np.float64), g_cm)
    cm_hi = np.interp(p_hi.astype(np.float64), g_pos.astype(np.float64), g_cm)
    span_mb = np.maximum((p_hi - p_lo) / 1e6, 1e-6)
    rate = (cm_hi - cm_lo) / span_mb
    valid &= rate >= min_cm_per_mb
    return valid


def make_cm_blocks(
    cm: np.ndarray,
    valid: np.ndarray,
    block_cm: float = 0.50,
    cm_min: float | None = None,
    cm_max: float | None = None,
) -> tuple[np.ndarray, int, np.ndarray]:
    """
    Assign each site to a contiguous block index 0..n_blocks-1 of width block_cm cM,
    or -1 if invalid. Returns (site_block, n_blocks, block_mid_cm).
    """
    if cm_min is None:
        cm_min = float(np.min(cm))
    if cm_max is None:
        cm_max = float(np.max(cm))
    n_blocks = max(1, int(math.ceil((cm_max - cm_min) / block_cm)))
    idx = np.floor((cm - cm_min) / block_cm).astype(np.int32)
    idx = np.clip(idx, 0, n_blocks - 1)
    idx[~valid] = -1
    mids = cm_min + (np.arange(n_blocks, dtype=np.float64) + 0.5) * block_cm
    return idx, n_blocks, mids


def unpack_common_haplotypes(
    bits_path: pathlib.Path, n_snps: int, n_sub_haps: int
) -> np.ndarray:
    """Load bitpacked common SNP matrix [n_snps, n_bytes] -> uint8 [n_sub_haps, n_snps] or uint64 words."""
    n_bytes = (n_sub_haps + 7) // 8
    raw = np.fromfile(bits_path, dtype=np.uint8)
    expected = n_snps * n_bytes
    if raw.size != expected:
        raise ValueError(f"Common bits size mismatch: {raw.size} != {expected}")
    return raw.reshape(n_snps, n_bytes)


def pack_hap_subset_u64(
    common_bits: np.ndarray, hap_indices: np.ndarray
) -> np.ndarray:
    """
    Extract selected haplotypes from common_bits [n_snps, n_bytes] and pack them
    along the SNP axis into uint64 words [len(hap_indices), n_words] for fast C IBD scan.
    """
    n_snps = common_bits.shape[0]
    n_haps = len(hap_indices)
    n_words = (n_snps + 63) // 64
    out = np.zeros((n_haps, n_words), dtype=np.uint64)
    # Extract alleles [n_snps, n_haps] cleanly in chunks to keep RAM tiny
    byte_idx = hap_indices >> 3
    bit_mask = (1 << (hap_indices & 7)).astype(np.uint8)
    # Unpack SNP chunks of 64
    for w in range(n_words):
        s0 = w * 64
        s1 = min(n_snps, s0 + 64)
        chunk = common_bits[s0:s1]  # [L, n_bytes]
        vals = (chunk[:, byte_idx] & bit_mask[None, :]) != 0  # [L, n_haps]
        # Pack L bits into uint64
        shifts = (np.uint64(1) << np.arange(s1 - s0, dtype=np.uint64))[:, None]
        out[:, w] = np.sum(vals.astype(np.uint64) * shifts, axis=0, dtype=np.uint64)
    return out


def extract_hap_alleles_u8(
    common_bits: np.ndarray, hap_indices: np.ndarray
) -> np.ndarray:
    """Return uint8 [len(hap_indices), n_snps] of 0/1 alleles for selected haplotypes."""
    byte_idx = hap_indices >> 3
    bit_mask = (1 << (hap_indices & 7)).astype(np.uint8)
    alleles = ((common_bits[:, byte_idx] & bit_mask[None, :]) != 0).astype(np.uint8)
    return np.ascontiguousarray(alleles.T)


def scan_phased_ibd_python(
    anc_u64: np.ndarray,
    tgt_u64: np.ndarray,
    n_snps: int,
    cm: np.ndarray,
    snp_block: np.ndarray,
    n_blocks: int,
    k_list: list[int],
    min_cm: float = 0.50,
    min_snps: int = 80,
    max_mm_rate: float = 0.003,
) -> np.ndarray:
    """Pure-Python reference implementation of scan_phased_ibd_blocks (for unit tests / fallback)."""
    n_anc_haps = anc_u64.shape[0]
    n_tgt_haps = tgt_u64.shape[0]
    n_targets = n_tgt_haps // 2
    n_k = len(k_list)
    out = np.zeros((n_k, n_targets, n_blocks), dtype=np.float32)

    # Unpack bits for clarity
    def unpack_row(row: np.ndarray) -> np.ndarray:
        arr = np.zeros(n_snps, dtype=np.uint8)
        for w, val in enumerate(row):
            v = int(val)
            b0 = w * 64
            while v:
                lsb = v & -v
                bit = lsb.bit_length() - 1
                idx = b0 + bit
                if idx < n_snps:
                    arr[idx] = 1
                v ^= lsb
        return arr

    anc_u8 = np.stack([unpack_row(r) for r in anc_u64], axis=0) if n_anc_haps else np.zeros((0, n_snps), np.uint8)
    tgt_u8 = np.stack([unpack_row(r) for r in tgt_u64], axis=0) if n_tgt_haps else np.zeros((0, n_snps), np.uint8)

    for th in range(n_tgt_haps):
        t = th // 2
        for ah in range(n_anc_haps):
            p0 = next((j for j, k in enumerate(k_list) if ah < 2 * k), n_k)
            if p0 >= n_k:
                continue
            mm = [-1] + np.flatnonzero(anc_u8[ah] != tgt_u8[th]).tolist() + [n_snps]
            i = 0
            while i < len(mm) - 1:
                start = mm[i] + 1
                if start >= n_snps:
                    break
                j = i + 1
                while j < len(mm) - 1:
                    end_cur = mm[j] - 1
                    next_start = mm[j] + 1
                    next_end = mm[j + 1] - 1
                    cur_snps = end_cur - start + 1
                    next_snps = next_end - next_start + 1
                    merged_snps = next_end - start + 1
                    n_int_mm = j - i
                    cur_cm = float(cm[end_cur] - cm[start]) if end_cur >= start else 0.0
                    next_cm = float(cm[next_end] - cm[next_start]) if next_end >= next_start and next_start < n_snps else 0.0
                    if (
                        (cur_snps >= 40 or cur_cm >= 0.15)
                        and (next_snps >= 40 or next_cm >= 0.15)
                        and merged_snps > 0
                        and (n_int_mm / merged_snps) <= max_mm_rate
                    ):
                        j += 1
                    else:
                        break
                end = mm[j] - 1
                seg_snps = end - start + 1
                if seg_snps >= min_snps and end >= start:
                    seg_cm = float(cm[end] - cm[start])
                    if seg_cm >= min_cm:
                        blks = snp_block[start : end + 1]
                        for b in np.unique(blks[blks >= 0]):
                            if seg_cm > out[p0, t, b]:
                                out[p0, t, b] = seg_cm
                i = j

    for p in range(1, n_k):
        out[p] = np.maximum(out[p], out[p - 1])
    return out


def scan_phased_ibd(
    anc_u64: np.ndarray,
    tgt_u64: np.ndarray,
    n_snps: int,
    cm: np.ndarray,
    snp_block: np.ndarray,
    n_blocks: int,
    k_list: list[int],
    lib_path: pathlib.Path | None = None,
    min_cm: float = 0.50,
    min_snps: int = 80,
    max_mm_rate: float = 0.003,
) -> np.ndarray:
    """Call compiled libibd_scan.so if available, else fallback to pure Python."""
    if lib_path is None or not lib_path.exists():
        return scan_phased_ibd_python(
            anc_u64, tgt_u64, n_snps, cm, snp_block, n_blocks, k_list,
            min_cm=min_cm, min_snps=min_snps, max_mm_rate=max_mm_rate,
        )
    lib = ctypes.CDLL(str(lib_path))
    lib.scan_phased_ibd_blocks.argtypes = [
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.POINTER(ctypes.c_float),
        ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int32,
        ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int32,
        ctypes.c_float,
        ctypes.c_int32,
        ctypes.c_float,
        ctypes.POINTER(ctypes.c_float),
    ]
    anc_c = np.ascontiguousarray(anc_u64, dtype=np.uint64)
    tgt_c = np.ascontiguousarray(tgt_u64, dtype=np.uint64)
    cm_c = np.ascontiguousarray(cm, dtype=np.float32)
    sb_c = np.ascontiguousarray(snp_block, dtype=np.int32)
    k_c = np.ascontiguousarray(k_list, dtype=np.int32)
    n_targets = tgt_c.shape[0] // 2
    out = np.zeros((len(k_list), n_targets, n_blocks), dtype=np.float32)
    lib.scan_phased_ibd_blocks(
        anc_c.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        tgt_c.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
        ctypes.c_int32(anc_c.shape[0]),
        ctypes.c_int32(tgt_c.shape[0]),
        ctypes.c_int32(n_snps),
        ctypes.c_int32(anc_c.shape[1]),
        cm_c.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
        sb_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        ctypes.c_int32(n_blocks),
        k_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        ctypes.c_int32(len(k_list)),
        ctypes.c_float(min_cm),
        ctypes.c_int32(min_snps),
        ctypes.c_float(max_mm_rate),
        out.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
    )
    return out


def paint_local_ancestry_3way(
    common_bits: np.ndarray,
    cm: np.ndarray,
    valid: np.ndarray,
    ref_hap_groups: list[np.ndarray],  # [amr_haps, eur_haps, afr_haps]
    target_haps: np.ndarray,           # [2 * n_targets]
    n_blocks: int,
    block_cm: float = 0.50,
    cm_min: float = 0.0,
    win_cm: float = 0.10,
    switch_per_morgan: float = 12.0,
    priors: tuple[float, float, float] = (0.30, 0.55, 0.15),
) -> tuple[np.ndarray, np.ndarray]:
    """
    3-way phased local-ancestry HMM (AMR / EUR / AFR) on 0.10 cM windows over common SNPs.
    Returns per-target per-0.50cM-block:
      - p_amr_any [n_targets, n_blocks]: max(P(AMR)_hap0, P(AMR)_hap1) averaged over 0.10 cM sub-windows
      - p_amr_mean [n_targets]: mean autosomal AMR ancestry fraction per target
    Uses strictly disjoint painting reference haplotypes.
    """
    # Restrict to valid sites with informative allele-frequency contrast
    valid_idx = np.flatnonzero(valid)
    sub_bits = common_bits[valid_idx]
    sub_cm = cm[valid_idx]

    # Compute smoothed reference allele frequencies [3, n_valid]
    freqs = np.zeros((3, len(valid_idx)), dtype=np.float64)
    for g, h_idx in enumerate(ref_hap_groups):
        alleles = extract_hap_alleles_u8(sub_bits, h_idx)  # [n_ref, n_valid]
        freqs[g] = (alleles.sum(axis=0) + 0.5) / (len(h_idx) + 1.0)

    # Keep ancestry-informative SNPs (max_g f - min_g f >= 0.15) to avoid noisy monomorphic sites
    ai_mask = (freqs.max(axis=0) - freqs.min(axis=0)) >= 0.15
    ai_idx = valid_idx[ai_mask]
    ai_cm = cm[ai_idx]
    ai_freqs = freqs[:, ai_mask]  # [3, n_ai]
    log_p1 = np.log(ai_freqs)
    log_p0 = np.log(1.0 - ai_freqs)

    # Bin into 0.10 cM sub-windows
    cm_max = float(np.max(cm))
    n_win = max(1, int(math.ceil((cm_max - cm_min) / win_cm)))
    w_idx = np.clip(np.floor((ai_cm - cm_min) / win_cm).astype(np.int32), 0, n_win - 1)
    win_mid = cm_min + (np.arange(n_win, dtype=np.float64) + 0.5) * win_cm
    win_to_blk = np.clip(np.floor((win_mid - cm_min) / block_cm).astype(np.int32), 0, n_blocks - 1)

    # Downweight LD inside each 0.10 cM window by effective independent SNP cap (<= 4 / 0.10 cM)
    win_counts = np.bincount(w_idx, minlength=n_win).astype(np.float64)
    snp_w = np.minimum(1.0, 4.0 / np.maximum(win_counts[w_idx], 1.0))

    # Extract target haplotype alleles [n_tgt_haps, n_ai]
    tgt_alleles = extract_hap_alleles_u8(common_bits[ai_idx], target_haps)  # [2*T, n_ai]
    n_th = tgt_alleles.shape[0]
    n_targets = n_th // 2

    # Compute window emissions [n_th, n_win, 3]
    # Vectorized via matrix multiply over window indicator or per-window sum
    emis = np.zeros((n_th, n_win, 3), dtype=np.float64)
    # Process by unique non-empty windows
    order = np.argsort(w_idx, kind="mergesort")
    w_sorted = w_idx[order]
    starts = np.searchsorted(w_sorted, np.arange(n_win), side="left")
    ends = np.searchsorted(w_sorted, np.arange(n_win), side="right")
    for w in range(n_win):
        s, e = starts[w], ends[w]
        if s == e:
            continue
        cols = order[s:e]
        a_sub = tgt_alleles[:, cols].astype(np.float64)  # [n_th, L]
        sw = snp_w[cols]
        for st in range(3):
            lp1 = log_p1[st, cols] * sw
            lp0 = log_p0[st, cols] * sw
            emis[:, w, st] = a_sub @ (lp1 - lp0) + float(np.sum(lp0))

    # Normalize emissions per window for numerical stability
    emis -= emis.max(axis=2, keepdims=True)
    emis_exp = np.exp(emis)

    # Transition matrix across step win_cm (in Morgans = win_cm / 100)
    pi = np.asarray(priors, dtype=np.float64)
    p_stay = math.exp(-switch_per_morgan * (win_cm / 100.0))
    trans = (1.0 - p_stay) * pi[None, :] + p_stay * np.eye(3)

    # Forward-backward in vectorized form across all n_th haplotypes simultaneously
    alpha = np.zeros((n_th, n_win, 3), dtype=np.float64)
    scale = np.zeros((n_th, n_win), dtype=np.float64)
    alpha[:, 0, :] = pi[None, :] * emis_exp[:, 0, :]
    scale[:, 0] = np.maximum(alpha[:, 0, :].sum(axis=1), 1e-300)
    alpha[:, 0, :] /= scale[:, 0, None]
    for w in range(1, n_win):
        alpha[:, w, :] = (alpha[:, w - 1, :] @ trans) * emis_exp[:, w, :]
        scale[:, w] = np.maximum(alpha[:, w, :].sum(axis=1), 1e-300)
        alpha[:, w, :] /= scale[:, w, None]

    beta = np.ones((n_th, 3), dtype=np.float64)
    post_amr = np.zeros((n_th, n_win), dtype=np.float64)
    post_amr[:, n_win - 1] = alpha[:, n_win - 1, 0]
    for w in range(n_win - 2, -1, -1):
        beta = (beta * emis_exp[:, w + 1, :]) @ trans.T
        beta /= np.maximum(beta.sum(axis=1, keepdims=True), 1e-300)
        g = alpha[:, w, :] * beta
        g /= np.maximum(g.sum(axis=1, keepdims=True), 1e-300)
        post_amr[:, w] = g[:, 0]

    # Map to 0.50 cM blocks: average posterior per copy, take max(hap0, hap1)
    p_amr_hap_blk = np.zeros((n_th, n_blocks), dtype=np.float64)
    for b in range(n_blocks):
        m = win_to_blk == b
        if np.any(m):
            p_amr_hap_blk[:, b] = post_amr[:, m].mean(axis=1)
    p_amr_any = np.maximum(p_amr_hap_blk[0::2], p_amr_hap_blk[1::2]).astype(np.float32)
    p_amr_mean = (0.5 * (post_amr[0::2].mean(axis=1) + post_amr[1::2].mean(axis=1))).astype(np.float32)
    return p_amr_any, p_amr_mean


def simulate_reads(
    dosage: np.ndarray,
    depth: float,
    noise_mode: str,
    seed: int,
    batch_site_mask: np.ndarray | None = None,
    deam_site_mask: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Simulate exact read counts (alt_reads, tot_reads) for diploid dosages in {0, 1, 2}.
    dosage shape: [n_samples, n_sites] uint8.
    If depth <= 0 (modern_diploid sentinel), returns exact diploid carrier (alt=dosage>=1, tot=1)
    with optional modern error if noise_mode != 'clean'.
    noise_mode in {'clean', 'err_0.5%', 'err_1.0%', 'batch_0.5%', 'deam_5%'}.
    """
    rng = np.random.default_rng(seed)
    n_samp, n_sites = dosage.shape

    if depth <= 0.0:
        # Modern diploid WGS: clean carrier call (alt=1 if dosage>=1 else 0; tot=1)
        alt = (dosage >= 1).astype(np.uint8)
        if noise_mode == "err_0.5%":
            flips = rng.random((n_samp, n_sites)) < 0.005
            alt = (alt ^ flips.astype(np.uint8)).astype(np.uint8)
        elif noise_mode == "err_1.0%":
            flips = rng.random((n_samp, n_sites)) < 0.010
            alt = (alt ^ flips.astype(np.uint8)).astype(np.uint8)
        elif noise_mode == "batch_0.5%" and batch_site_mask is not None:
            b_idx = np.flatnonzero(batch_site_mask)
            if len(b_idx):
                flips = rng.random((n_samp, len(b_idx))) < 0.25
                alt[:, b_idx] = np.maximum(alt[:, b_idx], flips.astype(np.uint8))
        tot = np.ones((n_samp, n_sites), dtype=np.uint8)
        return alt, tot

    # Low-coverage shotgun: Poisson read count per site
    tot = rng.poisson(depth, size=(n_samp, n_sites)).astype(np.uint16)
    # True minor-allele read probability before sequencing error: 0.0, 0.5, 1.0
    p_true = dosage.astype(np.float64) * 0.5

    eps = 0.0
    if noise_mode == "err_0.5%":
        eps = 0.005
    elif noise_mode == "err_1.0%":
        eps = 0.010

    p_obs = p_true * (1.0 - eps) + (1.0 - p_true) * eps

    if noise_mode == "batch_0.5%" and batch_site_mask is not None:
        # Fixed 0.5% of sites suffer 25% spurious minor-allele mismapping reads
        b_idx = np.flatnonzero(batch_site_mask)
        if len(b_idx):
            p_obs[:, b_idx] = p_true[:, b_idx] * 0.995 + (1.0 - p_true[:, b_idx]) * 0.25

    if noise_mode == "deam_5%" and deam_site_mask is not None:
        # 5% C->T / G->A deamination on susceptible transition sites (ref->minor conversion)
        d_idx = np.flatnonzero(deam_site_mask)
        if len(d_idx):
            p_obs[:, d_idx] = p_true[:, d_idx] + (1.0 - p_true[:, d_idx]) * 0.05

    alt = rng.binomial(tot, np.clip(p_obs, 0.0, 1.0)).astype(np.uint16)
    return alt, tot


def site_llr_matrix(
    alt: np.ndarray,
    tot: np.ndarray,
    p_bg: np.ndarray,
    is_modern_diploid: bool,
    e0: float = 0.005,
    positive_only: bool = False,
) -> np.ndarray:
    """
    Compute per-site read log-likelihood ratio [n_samples, n_sites] float32:
      H1: target shares one copy of an unphased-anchor allele (or sub-block haplotype)
      vs H0: drawn from background p_bg.
    For modern_diploid, marginalizing over which of the anchor's two chromosomes carries
    a heterozygous variant yields q1 = 0.50*(1-e0) + 0.50*q0 (~0.50), avoiding the
    catastrophic -5.3 nat penalty on the unshared anchor chromosome.
    When positive_only=True, ref-only observations contribute 0 (pure log-rarity
    evidence accumulation, immune to unshared-chromosome and breakpoint cancellation).
    """
    p_bg64 = np.clip(p_bg.astype(np.float64), 1e-6, 0.5)
    if is_modern_diploid:
        q0 = np.clip(2.0 * p_bg64 - p_bg64 * p_bg64, e0, 1.0 - e0)
        q1 = np.clip(0.5 * (1.0 - e0) + 0.5 * q0, q0 + 1e-6, 1.0 - e0)
    else:
        q0 = p_bg64 * (1.0 - e0) + (1.0 - p_bg64) * e0
        q1 = np.clip(0.25 + 0.5 * q0, q0 + 1e-6, 0.5)
    w_alt = np.log(q1 / q0).astype(np.float32)
    if positive_only:
        return alt.astype(np.float32) * w_alt[None, :]
    w_ref = np.log((1.0 - q1) / (1.0 - q0)).astype(np.float32)
    ref = (tot - alt).astype(np.float32)
    return alt.astype(np.float32) * w_alt[None, :] + ref * w_ref[None, :]


def score_anchor_blocks(
    site_llr: np.ndarray,           # [n_samples, n_sel] float32
    site_hit: np.ndarray,           # [n_samples, n_sel] uint8 (alt >= 1)
    site_block: np.ndarray,         # [n_sel] int32 in 0..n_blocks-1
    anchor_carriers: np.ndarray,    # [n_tracks, n_sel] uint8 (1 if track carries minor allele)
    n_blocks: int,
    min_block_sites: int = 3,
    min_hits: int = 2,
    apply_log_k_penalty: bool = False,
) -> np.ndarray:
    """
    Per-track (per-anchor or per-phased-haplotype) block LLR scorer.
    For each track t in 0..n_tracks-1 and block b with >= min_block_sites sites carried by track t:
      - Sum site_llr over sites in (b ∩ S_t)
      - Count distinct sites with site_hit >= 1 in (b ∩ S_t)
      - Gate on hits >= min_hits (else score = -1e9 sentinel -> mapped to floor 0.0 when no track fires)
    Takes max over tracks in each block.
    Returns [n_samples, n_blocks] float32 (0.0 where no track satisfies min_hits & positive LLR).
    """
    n_samples, _ = site_llr.shape
    n_tracks = anchor_carriers.shape[0]
    best = np.zeros((n_samples, n_blocks), dtype=np.float32)
    if n_tracks == 0 or site_llr.shape[1] == 0:
        return best

    # Group sites by block once for fast slicing
    order = np.argsort(site_block, kind="mergesort")
    sb_sorted = site_block[order]
    starts = np.searchsorted(sb_sorted, np.arange(n_blocks), side="left")
    ends = np.searchsorted(sb_sorted, np.arange(n_blocks), side="right")

    pen = float(math.log(max(n_tracks, 1))) if apply_log_k_penalty else 0.0

    for b in range(n_blocks):
        s, e = starts[b], ends[b]
        if e - s < min_block_sites:
            continue
        cols = order[s:e]
        # Track masks in this block: [n_tracks, L]
        m = anchor_carriers[:, cols]  # uint8
        track_n = m.sum(axis=1)
        active = np.flatnonzero(track_n >= min_block_sites)
        if len(active) == 0:
            continue
        m_act = m[active].astype(np.float32)          # [A, L]
        llr_sub = site_llr[:, cols]                    # [N, L]
        hit_sub = site_hit[:, cols].astype(np.float32) # [N, L]
        # Matrix multiply: [N, L] @ [L, A] -> [N, A]
        blk_llr = llr_sub @ m_act.T
        blk_hits = hit_sub @ m_act.T
        if min_hits > 0:
            blk_llr = np.where(blk_hits >= float(min_hits) - 1e-4, blk_llr - pen, 0.0)
        else:
            blk_llr = np.maximum(blk_llr - pen, 0.0)
        best[:, b] = np.maximum(best[:, b], blk_llr.max(axis=1))
    return best


def score_single_site_max_per_block(
    site_llr: np.ndarray,
    site_hit: np.ndarray,
    site_block: np.ndarray,
    active_site_mask: np.ndarray,
    n_blocks: int,
) -> np.ndarray:
    """Best single-site LLR inside each 0.50 cM block (gated on site_hit>=1, >=0)."""
    n_samples = site_llr.shape[0]
    out = np.zeros((n_samples, n_blocks), dtype=np.float32)
    sel = np.flatnonzero(active_site_mask)
    if len(sel) == 0:
        return out
    sb = site_block[sel]
    order = np.argsort(sb, kind="mergesort")
    sb_s = sb[order]
    starts = np.searchsorted(sb_s, np.arange(n_blocks), side="left")
    ends = np.searchsorted(sb_s, np.arange(n_blocks), side="right")
    for b in range(n_blocks):
        s, e = starts[b], ends[b]
        if s == e:
            continue
        cols = sel[order[s:e]]
        vals = np.where(site_hit[:, cols] >= 1, site_llr[:, cols], 0.0)
        out[:, b] = np.maximum(0.0, vals.max(axis=1))
    return out


def compute_auprc(y_true: np.ndarray, scores: np.ndarray) -> float:
    """Exact average precision (AUPRC) handling ties conservatively (tie-averaged step)."""
    y = y_true.astype(np.int8)
    n_pos = int(y.sum())
    if n_pos == 0 or n_pos == len(y):
        return 0.0
    # Group by unique descending score values so tied zeros don't bias precision
    order = np.argsort(-scores, kind="mergesort")
    s_sorted = scores[order]
    y_sorted = y[order]
    # Find boundaries of distinct score groups
    change = np.flatnonzero(np.diff(s_sorted) != 0)
    ends = np.concatenate([change, [len(s_sorted) - 1]])
    cum_tp = np.cumsum(y_sorted, dtype=np.float64)[ends]
    cum_n = (ends + 1).astype(np.float64)
    prec = cum_tp / cum_n
    rec = cum_tp / float(n_pos)
    rec_prev = np.concatenate([[0.0], rec[:-1]])
    return float(np.sum((rec - rec_prev) * prec))


def compute_auroc(y_true: np.ndarray, scores: np.ndarray) -> float:
    """Exact ROC AUC via Mann-Whitney rank statistic with mid-ranks for ties."""
    y = y_true.astype(np.int8)
    n_pos = int(y.sum())
    n_neg = len(y) - n_pos
    if n_pos == 0 or n_neg == 0:
        return 0.5
    order = np.argsort(scores, kind="mergesort")
    s_sorted = scores[order]
    ranks = np.empty(len(scores), dtype=np.float64)
    i = 0
    n = len(scores)
    while i < n:
        j = i + 1
        while j < n and s_sorted[j] == s_sorted[i]:
            j += 1
        avg_rank = 0.5 * (i + 1 + j)
        ranks[order[i:j]] = avg_rank
        i = j
    sum_pos_ranks = float(ranks[y == 1].sum())
    return (sum_pos_ranks - 0.5 * n_pos * (n_pos + 1)) / (n_pos * n_neg)


def recall_at_fdr(
    pos_scores: np.ndarray,
    neg_scores: np.ndarray,
    max_fdr: float = 0.05,
    neg_weight: float = 1.0,
) -> tuple[float, float, float]:
    """
    Find the lowest positive threshold tau > 0 where empirical FDR <= max_fdr:
      FDR(tau) = (FP(tau) * neg_weight) / (TP(tau) + FP(tau) * neg_weight).
    Returns (recall, achieved_fdr, threshold).
    If no threshold > 0 satisfies FDR <= max_fdr, returns (0.0, 1.0, inf).
    """
    n_pos = len(pos_scores)
    n_neg = len(neg_scores)
    if n_pos == 0 or n_neg == 0:
        return 0.0, 1.0, float("inf")
    p_nz = pos_scores[pos_scores > 0.0]
    if len(p_nz) == 0:
        return 0.0, 0.0, float("inf")
    cands = np.unique(p_nz)
    p_sorted = np.sort(pos_scores)
    n_sorted = np.sort(neg_scores)
    tp = n_pos - np.searchsorted(p_sorted, cands, side="left")
    fp = (n_neg - np.searchsorted(n_sorted, cands, side="left")) * float(neg_weight)
    fdr = fp / np.maximum(tp + fp, 1e-12)
    ok = np.flatnonzero((fdr <= max_fdr + 1e-12) & (tp > 0))
    if len(ok) == 0:
        return 0.0, 1.0, float("inf")
    best_i = int(ok[0])  # smallest tau => largest tp
    return float(tp[best_i] / n_pos), float(fdr[best_i]), float(cands[best_i])


def recall_at_fp_per_genome(
    pos_scores: np.ndarray,
    neg_scores: np.ndarray,
    n_ctrl_genomes: int,
    max_fp_per_genome: float = 0.05,
) -> tuple[float, float, float]:
    """Highest positive-block recall at <= max_fp_per_genome false blocks per control genome."""
    n_pos = len(pos_scores)
    if n_pos == 0 or n_ctrl_genomes <= 0:
        return 0.0, 0.0, float("inf")
    p_nz = pos_scores[pos_scores > 0.0]
    if len(p_nz) == 0:
        return 0.0, 0.0, float("inf")
    cands = np.unique(p_nz)
    p_sorted = np.sort(pos_scores)
    n_sorted = np.sort(neg_scores)
    tp = n_pos - np.searchsorted(p_sorted, cands, side="left")
    fp = len(neg_scores) - np.searchsorted(n_sorted, cands, side="left")
    fp_pg = fp / float(n_ctrl_genomes)
    ok = np.flatnonzero((fp_pg <= max_fp_per_genome + 1e-12) & (tp > 0))
    if len(ok) == 0:
        return 0.0, float(fp_pg[-1]) if len(fp_pg) else 0.0, float("inf")
    best_i = int(ok[0])
    return float(tp[best_i] / n_pos), float(fp_pg[best_i]), float(cands[best_i])


def tpr_at_fpr(
    pos_scores: np.ndarray,
    neg_scores: np.ndarray,
    max_fpr: float = 0.05,
    require_positive_tau: bool = True,
) -> tuple[float, float, float]:
    """
    Highest TPR among thresholds tau with control FPR(score >= tau) <= max_fpr.
    For non-negative sparse scores (require_positive_tau=True), restricts tau > 0
    so zero-ties are never called positive; for signed LLR baselines, set
    require_positive_tau=False.
    Returns (tpr, achieved_fpr, threshold).
    """
    n_pos = len(pos_scores)
    n_neg = len(neg_scores)
    if n_pos == 0 or n_neg == 0:
        return 0.0, 0.0, float("inf")
    if require_positive_tau:
        cands = np.unique(np.concatenate([pos_scores[pos_scores > 0.0], neg_scores[neg_scores > 0.0]]))
    else:
        cands = np.unique(np.concatenate([pos_scores, neg_scores]))
    if len(cands) == 0:
        return 0.0, 0.0, float("inf")
    p_s = np.sort(pos_scores)
    n_s = np.sort(neg_scores)
    tp = n_pos - np.searchsorted(p_s, cands, side="left")
    fp = n_neg - np.searchsorted(n_s, cands, side="left")
    fpr = fp / float(n_neg)
    ok = np.flatnonzero(fpr <= max_fpr + 1e-12)
    if len(ok) == 0:
        return 0.0, 1.0, float("inf")
    best_i = int(ok[0])
    return float(tp[best_i] / n_pos), float(fpr[best_i]), float(cands[best_i])


def paired_bootstrap_recall_diff(
    scores_a: np.ndarray,       # [n_targets, n_blocks]
    scores_b: np.ndarray,       # [n_targets, n_blocks]
    pos_mask: np.ndarray,       # [n_targets, n_blocks] bool
    neg_scores_a: np.ndarray,   # [n_ctrl, n_blocks]
    neg_scores_b: np.ndarray,   # [n_ctrl, n_blocks]
    neg_mask: np.ndarray,       # [n_ctrl, n_blocks] bool (valid blocks)
    max_fdr: float = 0.05,
    neg_weight: float = 1.0,
    n_boot: int = 400,
    seed: int = 88001,
) -> tuple[float, float, float, float, float]:
    """
    Paired target+control bootstrap of (recall_a - recall_b) at <= max_fdr empirical locus FDR.
    Returns (rec_a, rec_b, diff, ci_lo, ci_hi).
    """
    rec_a, _, _ = recall_at_fdr(scores_a[pos_mask], neg_scores_a[neg_mask], max_fdr=max_fdr, neg_weight=neg_weight)
    rec_b, _, _ = recall_at_fdr(scores_b[pos_mask], neg_scores_b[neg_mask], max_fdr=max_fdr, neg_weight=neg_weight)
    diff = rec_a - rec_b
    n_t = scores_a.shape[0]
    n_c = neg_scores_a.shape[0]
    rng = np.random.default_rng(seed)
    diffs = np.empty(n_boot, dtype=np.float64)
    pos_a_list = [scores_a[i][pos_mask[i]] for i in range(n_t)]
    pos_b_list = [scores_b[i][pos_mask[i]] for i in range(n_t)]
    neg_a_list = [neg_scores_a[i][neg_mask[i]] for i in range(n_c)]
    neg_b_list = [neg_scores_b[i][neg_mask[i]] for i in range(n_c)]
    for b in range(n_boot):
        ti = rng.integers(0, n_t, size=n_t)
        ci = rng.integers(0, n_c, size=n_c)
        pa = np.concatenate([pos_a_list[i] for i in ti]) if n_t else np.empty(0)
        pb = np.concatenate([pos_b_list[i] for i in ti]) if n_t else np.empty(0)
        na = np.concatenate([neg_a_list[i] for i in ci]) if n_c else np.empty(0)
        nb = np.concatenate([neg_b_list[i] for i in ci]) if n_c else np.empty(0)
        ra, _, _ = recall_at_fdr(pa, na, max_fdr=max_fdr, neg_weight=neg_weight)
        rb, _, _ = recall_at_fdr(pb, nb, max_fdr=max_fdr, neg_weight=neg_weight)
        diffs[b] = ra - rb
    lo, hi = np.quantile(diffs, [0.025, 0.975])
    return rec_a, rec_b, diff, float(lo), float(hi)
