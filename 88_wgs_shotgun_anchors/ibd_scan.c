/*
 * ibd_scan.c
 *
 * Exact phased WGS IBD segment finder on bitpacked common-SNP haplotypes.
 * Compiles to a shared library (libibd_scan.so) called via ctypes from wgs_core.py.
 *
 * For each target individual t (haplotypes 2*t, 2*t+1) and each anchor haplotype
 * h in 0..2*K_max-1 (grouped by anchor index a = h/2), identifies maximal shared
 * phased stretches on the common SNP scaffold allowing isolated single-SNP
 * genotyping/phasing errors (two exact runs separated by 1 discordant SNP are
 * merged provided total mismatch rate <= max_mm_rate, e.g. 0.001, and each
 * accepted segment spans >= min_cm cM and >= min_snps SNPs).
 *
 * Records for each (prefix_idx p for K_list[p], target t, block b) the maximum
 * shared IBD segment length (in cM) overlapping block b.
 *
 * Compile:
 *   gcc -O3 -shared -fPIC -Wall ibd_scan.c -o libibd_scan.so
 */

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

void scan_phased_ibd_blocks(
    const uint64_t *anc_bits,   /* [n_anc_haps * n_words] */
    const uint64_t *tgt_bits,   /* [n_tgt_haps * n_words] */
    int32_t n_anc_haps,
    int32_t n_tgt_haps,         /* = 2 * n_targets */
    int32_t n_snps,
    int32_t n_words,
    const float *cm,            /* [n_snps] monotonic genetic map position */
    const int32_t *snp_block,   /* [n_snps] 0..n_blocks-1 or -1 if masked */
    int32_t n_blocks,
    const int32_t *k_list,      /* ascending anchor counts, e.g. {1,2,4,8,16} */
    int32_t n_k,
    float min_cm,
    int32_t min_snps,
    float max_mm_rate,
    float *out_max_cm           /* [n_k * n_targets * n_blocks], pre-zeroed */
) {
    int32_t n_targets = n_tgt_haps / 2;
    /* Temporary buffer for mismatch positions along one haplotype pair */
    int32_t *mm_pos = (int32_t *)malloc((size_t)(n_snps + 2) * sizeof(int32_t));
    if (!mm_pos) return;

    /* Precompute anchor-hap -> smallest prefix index p where h < 2 * k_list[p] */
    int32_t *hap_min_p = (int32_t *)malloc((size_t)n_anc_haps * sizeof(int32_t));
    for (int32_t h = 0; h < n_anc_haps; h++) {
        int32_t p = n_k;
        for (int32_t j = 0; j < n_k; j++) {
            if (h < 2 * k_list[j]) { p = j; break; }
        }
        hap_min_p[h] = p;
    }

    /* Per-target per-block temp array for each anchor-prefix */
    size_t blk_stride = (size_t)n_blocks;
    size_t tgt_stride = (size_t)n_targets * blk_stride;

    for (int32_t th = 0; th < n_tgt_haps; th++) {
        int32_t t = th / 2;
        const uint64_t *tb = tgt_bits + (size_t)th * (size_t)n_words;

        for (int32_t ah = 0; ah < n_anc_haps; ah++) {
            int32_t p0 = hap_min_p[ah];
            if (p0 >= n_k) continue;
            const uint64_t *ab = anc_bits + (size_t)ah * (size_t)n_words;

            /* Collect all mismatch SNP indices via fast bit-scanning */
            int32_t n_mm = 0;
            mm_pos[n_mm++] = -1;
            for (int32_t w = 0; w < n_words; w++) {
                uint64_t x = ab[w] ^ tb[w];
                int32_t base = w * 64;
                while (x) {
                    int bit = __builtin_ctzll(x);
                    int32_t idx = base + bit;
                    if (idx < n_snps) mm_pos[n_mm++] = idx;
                    x &= (x - 1);
                }
            }
            mm_pos[n_mm++] = n_snps;

            /* Two-pointer scan over mismatch list allowing up to floor(len * max_mm_rate)
             * isolated mismatches inside a shared segment (and <= 1 mismatch per 100 SNPs locally). */
            int32_t i = 0;
            while (i < n_mm - 1) {
                /* Start of candidate run is mm_pos[i] + 1 */
                int32_t start = mm_pos[i] + 1;
                if (start >= n_snps) break;
                int32_t j = i + 1;
                /* Extend across isolated mismatches if next exact run is >= 0.15 cM or >= 30 SNPs
                 * and cumulative mismatch rate stays <= max_mm_rate */
                while (j < n_mm - 1) {
                    int32_t end_cur = mm_pos[j] - 1;
                    int32_t next_start = mm_pos[j] + 1;
                    int32_t next_end = mm_pos[j + 1] - 1;
                    int32_t cur_snps = end_cur - start + 1;
                    int32_t next_snps = next_end - next_start + 1;
                    int32_t merged_snps = next_end - start + 1;
                    int32_t n_internal_mm = j - i;
                    float next_cm = (next_end >= next_start && next_start < n_snps)
                                        ? (cm[next_end] - cm[next_start]) : 0.0f;
                    /* Require both sides to look IBD-like and mismatch density <= max_mm_rate */
                    if ((cur_snps >= 40 || (end_cur >= start && (cm[end_cur] - cm[start]) >= 0.15f)) &&
                        (next_snps >= 40 || next_cm >= 0.15f) &&
                        merged_snps > 0 &&
                        ((float)n_internal_mm / (float)merged_snps) <= max_mm_rate) {
                        j++;
                    } else {
                        break;
                    }
                }
                int32_t end = mm_pos[j] - 1;
                int32_t seg_snps = end - start + 1;
                if (seg_snps >= min_snps && end >= start) {
                    float seg_cm = cm[end] - cm[start];
                    if (seg_cm >= min_cm) {
                        /* Paint all blocks covered by [start..end] */
                        int32_t prev_b = -2;
                        for (int32_t s = start; s <= end; s++) {
                            int32_t b = snp_block[s];
                            if (b >= 0 && b != prev_b) {
                                prev_b = b;
                                float *dst = out_max_cm + (size_t)p0 * tgt_stride + (size_t)t * blk_stride + (size_t)b;
                                if (seg_cm > *dst) *dst = seg_cm;
                            }
                        }
                    }
                }
                i = j;
            }
        }
    }

    /* Propagate prefix maxima across p = 1..n_k-1 (since K_list is nested!) */
    for (int32_t p = 1; p < n_k; p++) {
        const float *prev = out_max_cm + (size_t)(p - 1) * tgt_stride;
        float *curr = out_max_cm + (size_t)p * tgt_stride;
        for (size_t idx = 0; idx < tgt_stride; idx++) {
            if (prev[idx] > curr[idx]) curr[idx] = prev[idx];
        }
    }

    free(hap_min_p);
    free(mm_pos);
}
