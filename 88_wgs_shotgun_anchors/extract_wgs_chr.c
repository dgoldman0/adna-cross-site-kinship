/*
 * extract_wgs_chr.c
 *
 * Fast, deterministic htslib extractor for Study 88 Phase-0 zero-download WGS pilot.
 * Reads a phased GRCh37 1000 Genomes Phase 3 biallelic SNP BCF for one chromosome
 * and writes compact binary tables for a specified subset of samples:
 *   1. Rare/outgroup-filtered transversions (CSR sparse carrier haplotype indices)
 *   2. Common phased scaffold (1-bit-per-haplotype packed matrix: all 1240K SNPs +
 *      spaced >= 1 kb common MAF>=5% WGS SNPs) for exact phased IBD & local-ancestry painting
 *   3. Optional rare transitions (CSR) when --emit-ts is passed (for UDG=minus damage control)
 *
 * Compile on geekom:
 *   gcc -O3 -Wall -I$HTS_INC -L$HTS_LIB -Wl,-rpath,$HTS_LIB \
 *       extract_wgs_chr.c -lhts -lm -o extract_wgs_chr
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <htslib/vcf.h>
#include <htslib/hts.h>

typedef struct {
    int32_t pos;
    uint8_t ref_b;
    uint8_t alt_b;
} Site1240k;

static int cmp_pos(const void *a, const void *b) {
    int32_t pa = ((const Site1240k *)a)->pos;
    int32_t pb = ((const Site1240k *)b)->pos;
    return (pa > pb) - (pa < pb);
}

static uint8_t base_code(const char *s) {
    if (!s || s[0] == '\0' || s[1] != '\0') return 0;
    switch (s[0]) {
        case 'A': case 'a': return 1;
        case 'C': case 'c': return 2;
        case 'G': case 'g': return 3;
        case 'T': case 't': return 4;
        default: return 0;
    }
}

static int is_transversion(uint8_t r, uint8_t a) {
    if (r == 0 || a == 0 || r == a) return 0;
    int r_pur = (r == 1 || r == 3);
    int a_pur = (a == 1 || a == 3);
    return r_pur != a_pur;
}

static int is_unambig_tv(uint8_t r, uint8_t a) {
    /* A<->C (1,2) or G<->T (3,4) */
    if ((r == 1 && a == 2) || (r == 2 && a == 1)) return 1;
    if ((r == 3 && a == 4) || (r == 4 && a == 3)) return 1;
    return 0;
}

static int is_1240k_match(const Site1240k *arr, size_t n, int32_t pos, uint8_t r, uint8_t a) {
    size_t lo = 0, hi = n;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (arr[mid].pos < pos) lo = mid + 1;
        else hi = mid;
    }
    while (lo < n && arr[lo].pos == pos) {
        if ((arr[lo].ref_b == r && arr[lo].alt_b == a) ||
            (arr[lo].ref_b == a && arr[lo].alt_b == r)) {
            return 1;
        }
        lo++;
    }
    return 0;
}

/* Sample-group bitmask file: one line per BCF sample (or sample_idx<tab>group_mask)
 * Bit 0: in_subset (keep in extracted matrix)
 * Bit 1: bg_eur (Regime 1 EUR_bg_ref: 45 GBR + 45 CEU)
 * Bit 2: bg_nonamr (Regime 2 NonAMR_bg_ref: EUR+AFR)
 * Bit 3: bg_eas_ext (Regime 2 extra EAS bg: 53 CHB + 104 JPT)
 * Bit 4: bg_reg3_eur (Regime 3 EUR_bg_ref: 35 GBR + 35 CEU)
 */

typedef struct {
    int32_t pos;
    uint8_t ref_b;
    uint8_t alt_b;
    uint8_t flags;      /* bit0: is_1240k, bit1: is_unambig_tv, bit2: minor_is_ref, bit3: is_tv */
    uint8_t pad;
    uint32_t csr_start; /* offset into uint16 carrier haplotype array */
    uint32_t csr_len;   /* number of carrier haplotypes in subset */
} RareSiteRec;

typedef struct {
    int32_t pos;
    uint8_t ref_b;
    uint8_t alt_b;
    uint8_t flags;      /* bit0: is_1240k, bit1: is_tv, bit2: is_unambig_tv */
    uint8_t pad;
    uint32_t ac_sub;
} CommonSiteRec;

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr, "Usage: %s <bcf> <sites_1240k.tsv> <sample_masks.tsv> <out_prefix> <emit_ts:0|1>\n", argv[0]);
        return 1;
    }
    const char *bcf_path = argv[1];
    const char *sites_path = argv[2];
    const char *masks_path = argv[3];
    const char *out_prefix = argv[4];
    int emit_ts = atoi(argv[5]);

    /* 1. Load 1240K sites */
    FILE *fs = fopen(sites_path, "r");
    if (!fs) { perror("fopen sites_1240k"); return 1; }
    size_t s_cap = 32768, s_len = 0;
    Site1240k *sites = malloc(s_cap * sizeof(Site1240k));
    char line[256];
    while (fgets(line, sizeof(line), fs)) {
        char cbuf[32], rbuf[16], abuf[16];
        int32_t pos = 0;
        if (sscanf(line, "%31s\t%d\t%15s\t%15s", cbuf, &pos, rbuf, abuf) >= 4) {
            if (s_len == s_cap) {
                s_cap *= 2;
                sites = realloc(sites, s_cap * sizeof(Site1240k));
            }
            sites[s_len].pos = pos;
            sites[s_len].ref_b = base_code(rbuf);
            sites[s_len].alt_b = base_code(abuf);
            s_len++;
        }
    }
    fclose(fs);
    qsort(sites, s_len, sizeof(Site1240k), cmp_pos);

    /* 2. Open BCF */
    htsFile *fp = hts_open(bcf_path, "r");
    if (!fp) { fprintf(stderr, "Failed to open BCF: %s\n", bcf_path); return 1; }
    bcf_hdr_t *hdr = bcf_hdr_read(fp);
    if (!hdr) { fprintf(stderr, "Failed to read BCF header\n"); return 1; }
    int n_bcf = bcf_hdr_nsamples(hdr);

    /* 3. Load sample masks matching BCF order */
    uint8_t *smask = calloc((size_t)n_bcf, sizeof(uint8_t));
    int32_t *bcf_to_sub = malloc((size_t)n_bcf * sizeof(int32_t));
    for (int i = 0; i < n_bcf; i++) bcf_to_sub[i] = -1;

    FILE *fm = fopen(masks_path, "r");
    if (!fm) { perror("fopen sample_masks"); return 1; }
    int n_sub = 0;
    int an_bg[4] = {0, 0, 0, 0};
    while (fgets(line, sizeof(line), fm)) {
        if (line[0] == '#' || strncmp(line, "bcf_idx", 7) == 0) continue;
        int idx = -1, m = 0;
        char sname[64];
        if (sscanf(line, "%d\t%63s\t%d", &idx, sname, &m) == 3) {
            if (idx < 0 || idx >= n_bcf) {
                fprintf(stderr, "Invalid bcf_idx %d\n", idx);
                return 1;
            }
            if (strcmp(hdr->samples[idx], sname) != 0) {
                fprintf(stderr, "Sample mismatch at %d: %s vs %s\n", idx, hdr->samples[idx], sname);
                return 1;
            }
            smask[idx] = (uint8_t)m;
            if (m & 1) {
                bcf_to_sub[idx] = n_sub++;
                if (m & 2) an_bg[0] += 2;
                if (m & 4) an_bg[1] += 2;
                if (m & 8) an_bg[2] += 2;
                if (m & 16) an_bg[3] += 2;
            }
        }
    }
    fclose(fm);
    int n_sub_haps = 2 * n_sub;
    int n_bytes_common = (n_sub_haps + 7) / 8;
    if (n_sub_haps > 65535) {
        fprintf(stderr, "Too many subset haplotypes for uint16: %d\n", n_sub_haps);
        return 1;
    }

    /* Open output files */
    char p_rtv_meta[512], p_rtv_csr[512], p_com_meta[512], p_com_bits[512], p_rts_meta[512], p_rts_csr[512];
    snprintf(p_rtv_meta, sizeof(p_rtv_meta), "%s.rare_tv.meta.bin", out_prefix);
    snprintf(p_rtv_csr,  sizeof(p_rtv_csr),  "%s.rare_tv.csr.bin",  out_prefix);
    snprintf(p_com_meta, sizeof(p_com_meta), "%s.common.meta.bin",  out_prefix);
    snprintf(p_com_bits, sizeof(p_com_bits), "%s.common.bits.bin",  out_prefix);
    snprintf(p_rts_meta, sizeof(p_rts_meta), "%s.rare_ts.meta.bin", out_prefix);
    snprintf(p_rts_csr,  sizeof(p_rts_csr),  "%s.rare_ts.csr.bin",  out_prefix);

    FILE *f_rtv_meta = fopen(p_rtv_meta, "wb");
    FILE *f_rtv_csr  = fopen(p_rtv_csr,  "wb");
    FILE *f_com_meta = fopen(p_com_meta, "wb");
    FILE *f_com_bits = fopen(p_com_bits, "wb");
    FILE *f_rts_meta = emit_ts ? fopen(p_rts_meta, "wb") : NULL;
    FILE *f_rts_csr  = emit_ts ? fopen(p_rts_csr,  "wb") : NULL;

    uint16_t *hap_buf = malloc((size_t)n_sub_haps * sizeof(uint16_t));
    uint8_t *bit_buf = malloc((size_t)n_bytes_common);

    bcf1_t *rec = bcf_init();
    int32_t *gt_arr = NULL;
    int ngt_arr = 0;

    uint32_t rtv_csr_off = 0, rts_csr_off = 0;
    uint64_t n_total = 0, n_rtv = 0, n_rts = 0, n_com = 0, n_rtv_1240k = 0;
    int32_t last_non1240k_com_pos = -1000000;

    /* Max bg allele count for rare filter (2% ceiling in C; Python applies exact 0.5%/1% per regime) */
    int max_bg[4];
    for (int g = 0; g < 4; g++) {
        max_bg[g] = (int)ceil(0.02 * an_bg[g]) + 1;
    }

    while (bcf_read(fp, hdr, rec) == 0) {
        n_total++;
        if (rec->n_allele != 2) continue;
        bcf_unpack(rec, BCF_UN_STR);
        uint8_t rb = base_code(rec->d.allele[0]);
        uint8_t ab = base_code(rec->d.allele[1]);
        if (rb == 0 || ab == 0 || rb == ab) continue;

        int tv = is_transversion(rb, ab);
        int utv = is_unambig_tv(rb, ab);
        int32_t pos = (int32_t)(rec->pos + 1); /* 1-based GRCh37 */
        int in_1240k = is_1240k_match(sites, s_len, pos, rb, ab);

        /* Skip non-1240K transitions unless emit_ts or potentially common */
        int ngt = bcf_get_genotypes(hdr, rec, &gt_arr, &ngt_arr);
        if (ngt != 2 * n_bcf) continue;

        int ac_sub = 0;
        int ac_bg[4] = {0, 0, 0, 0};
        for (int i = 0; i < n_bcf; i++) {
            uint8_t m = smask[i];
            if (!(m & 1)) continue;
            int a0 = bcf_gt_allele(gt_arr[2 * i]);
            int a1 = bcf_gt_allele(gt_arr[2 * i + 1]);
            int s = (a0 == 1) + (a1 == 1);
            if (s) {
                ac_sub += s;
                if (m & 2) ac_bg[0] += s;
                if (m & 4) ac_bg[1] += s;
                if (m & 8) ac_bg[2] += s;
                if (m & 16) ac_bg[3] += s;
            }
        }
        /* Must be polymorphic with AC >= 2 in subset */
        if (ac_sub < 2 || ac_sub > n_sub_haps - 2) continue;

        /* 1. Common scaffold: all 1240K polymorphic SNPs OR spaced >= 1000 bp MAF>=5% SNPs */
        int maf_min = (int)(0.05 * n_sub_haps);
        int is_maf5 = (ac_sub >= maf_min && ac_sub <= n_sub_haps - maf_min);
        if (in_1240k || (is_maf5 && (pos - last_non1240k_com_pos >= 1000))) {
            memset(bit_buf, 0, (size_t)n_bytes_common);
            for (int i = 0; i < n_bcf; i++) {
                int si = bcf_to_sub[i];
                if (si < 0) continue;
                int a0 = bcf_gt_allele(gt_arr[2 * i]);
                int a1 = bcf_gt_allele(gt_arr[2 * i + 1]);
                int h0 = 2 * si;
                int h1 = h0 + 1;
                if (a0 == 1) bit_buf[h0 >> 3] |= (uint8_t)(1u << (h0 & 7));
                if (a1 == 1) bit_buf[h1 >> 3] |= (uint8_t)(1u << (h1 & 7));
            }
            CommonSiteRec crec;
            crec.pos = pos;
            crec.ref_b = rb;
            crec.alt_b = ab;
            crec.flags = (uint8_t)((in_1240k ? 1 : 0) | (tv ? 2 : 0) | (utv ? 4 : 0));
            crec.pad = 0;
            crec.ac_sub = (uint32_t)ac_sub;
            fwrite(&crec, sizeof(CommonSiteRec), 1, f_com_meta);
            fwrite(bit_buf, 1, (size_t)n_bytes_common, f_com_bits);
            n_com++;
            if (!in_1240k) last_non1240k_com_pos = pos;
        }

        /* 2. Rare TV (or rare TS if emit_ts) if rare (<= 2%) in ANY bg group for ALT or REF */
        if (!tv && !emit_ts) continue;
        int alt_rare = (ac_bg[0] <= max_bg[0]) || (ac_bg[1] <= max_bg[1]) ||
                       (ac_bg[3] <= max_bg[3]);
        int ref_rare = ((an_bg[0] - ac_bg[0]) <= max_bg[0]) ||
                       ((an_bg[1] - ac_bg[1]) <= max_bg[1]) ||
                       ((an_bg[3] - ac_bg[3]) <= max_bg[3]);
        if (!alt_rare && !ref_rare) continue;

        for (int pol = 0; pol < 2; pol++) {
            int want_allele = (pol == 0) ? 1 : 0;
            if (pol == 0 && !alt_rare) continue;
            if (pol == 1 && !ref_rare) continue;
            uint32_t n_car = 0;
            for (int i = 0; i < n_bcf; i++) {
                int si = bcf_to_sub[i];
                if (si < 0) continue;
                int a0 = bcf_gt_allele(gt_arr[2 * i]);
                int a1 = bcf_gt_allele(gt_arr[2 * i + 1]);
                if (a0 == want_allele) hap_buf[n_car++] = (uint16_t)(2 * si);
                if (a1 == want_allele) hap_buf[n_car++] = (uint16_t)(2 * si + 1);
            }
            if (n_car < 2) continue;
            RareSiteRec rrec;
            rrec.pos = pos;
            rrec.ref_b = rb;
            rrec.alt_b = ab;
            rrec.flags = (uint8_t)((in_1240k ? 1 : 0) | (utv ? 2 : 0) | (pol ? 4 : 0) | (tv ? 8 : 0));
            rrec.pad = 0;
            rrec.csr_len = n_car;
            if (tv) {
                rrec.csr_start = rtv_csr_off;
                fwrite(&rrec, sizeof(RareSiteRec), 1, f_rtv_meta);
                fwrite(hap_buf, sizeof(uint16_t), n_car, f_rtv_csr);
                rtv_csr_off += n_car;
                n_rtv++;
                if (in_1240k) n_rtv_1240k++;
            } else if (emit_ts) {
                rrec.csr_start = rts_csr_off;
                fwrite(&rrec, sizeof(RareSiteRec), 1, f_rts_meta);
                fwrite(hap_buf, sizeof(uint16_t), n_car, f_rts_csr);
                rts_csr_off += n_car;
                n_rts++;
            }
        }
    }

    fprintf(stderr, "DONE %s: total=%llu n_sub=%d n_com=%llu n_rtv=%llu (1240k=%llu csr=%u) n_rts=%llu (csr=%u)\n",
            out_prefix,
            (unsigned long long)n_total, n_sub,
            (unsigned long long)n_com,
            (unsigned long long)n_rtv, (unsigned long long)n_rtv_1240k, rtv_csr_off,
            (unsigned long long)n_rts, rts_csr_off);

    free(gt_arr);
    bcf_destroy(rec);
    bcf_hdr_destroy(hdr);
    hts_close(fp);
    fclose(f_rtv_meta);
    fclose(f_rtv_csr);
    fclose(f_com_meta);
    fclose(f_com_bits);
    if (f_rts_meta) fclose(f_rts_meta);
    if (f_rts_csr) fclose(f_rts_csr);
    free(hap_buf);
    free(bit_buf);
    free(smask);
    free(bcf_to_sub);
    free(sites);
    return 0;
}
