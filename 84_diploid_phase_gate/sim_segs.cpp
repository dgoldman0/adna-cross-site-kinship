// Exact segment-tracking Wright-Fisher demography on chromosomes 19-22.
// Follows Study 81/82 mating rules (N=80 adults, no sibling mating, mild father
// skew, no shared parents or grandparents within each 8-person sample) while
// tracking exact crossover breakpoints so full-chromosome genotypes paint cleanly.

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <random>
#include <vector>

namespace {
using RNG = std::mt19937_64;
constexpr int N = 80;
constexpr int PAIRS = 40;
constexpr int SAMPLE = 8;

struct Seg {
    double end;
    int32_t hap;
};

using Hap = std::vector<Seg>;

struct Adult {
    Hap h[2];
    int sib;
    int gp[2];
};

using Pop = std::array<Adult, N>;

Hap recombine(const Hap &a, const Hap &b, double length, RNG &rng, int64_t &xo_total) {
    int side = static_cast<int>(rng() & 1ULL);
    std::poisson_distribution<int> pois(length);
    int k = pois(rng);
    xo_total += k;
    if (k == 0) return side == 0 ? a : b;

    std::uniform_real_distribution<double> uni(0.0, length);
    std::vector<double> cuts(k);
    for (int i = 0; i < k; ++i) cuts[i] = uni(rng);
    std::sort(cuts.begin(), cuts.end());

    Hap out;
    out.reserve(a.size() + b.size() + k);
    double pos = 0.0;
    size_t ia = 0, ib = 0;
    auto append = [&](double seg_end, int32_t hap) {
        if (seg_end <= pos) return;
        if (!out.empty() && out.back().hap == hap) {
            out.back().end = seg_end;
        } else {
            out.push_back({seg_end, hap});
        }
        pos = seg_end;
    };

    for (int c = 0; c <= k; ++c) {
        double lim = (c < k) ? cuts[c] : length;
        if (lim <= pos) {
            side ^= 1;
            continue;
        }
        const Hap &src = (side == 0) ? a : b;
        size_t &idx = (side == 0) ? ia : ib;
        while (idx < src.size() && src[idx].end <= pos) ++idx;
        while (idx < src.size() && src[idx].end < lim) {
            append(src[idx].end, src[idx].hap);
            ++idx;
        }
        if (idx < src.size()) {
            append(lim, src[idx].hap);
        }
        side ^= 1;
    }
    assert(!out.empty() && out.back().end == length);
    return out;
}

bool sample_pop(const Pop &p, std::vector<Adult> &dest, RNG &rng) {
    std::array<int, N> ids;
    for (int i = 0; i < N; ++i) ids[i] = i;
    for (int round = 0; round < 256; ++round) {
        std::shuffle(ids.begin(), ids.end(), rng);
        bool used[PAIRS]{};
        bool children[PAIRS]{};
        std::array<int, SAMPLE> picked{};
        int n = 0;
        for (int i : ids) {
            const auto &a = p[i];
            int u = a.gp[0], v = a.gp[1];
            if (u >= 0 && used[u]) continue;
            if (v >= 0 && used[v]) continue;
            if (a.sib >= 0 && a.sib < PAIRS && children[a.sib]) continue;
            if (u >= 0) used[u] = true;
            if (v >= 0) used[v] = true;
            if (a.sib >= 0 && a.sib < PAIRS) children[a.sib] = true;
            picked[n++] = i;
            if (n == SAMPLE) {
                for (int j = 0; j < SAMPLE; ++j) dest.push_back(p[picked[j]]);
                return true;
            }
        }
    }
    return false;
}

int advance(Pop &p, int gens, double length, RNG &rng, RNG &samp_rng,
            std::vector<Adult> *out, int64_t &xo_total) {
    int retries = 0;
    Pop temp;
    Pop *from = &p;
    Pop *to = &temp;
    std::array<int, PAIRS> mothers, fathers;
    for (int j = 0; j < PAIRS; ++j) mothers[j] = j + PAIRS;

    for (int gen = 0; gen < gens; ++gen) {
        bool valid = false;
        do {
            std::shuffle(mothers.begin(), mothers.end(), rng);
            valid = true;
            for (int j = 0; j < PAIRS; ++j) {
                if ((*from)[j].sib == (*from)[mothers[j]].sib) {
                    valid = false;
                    break;
                }
            }
        } while (!valid);
        for (int j = 0; j < PAIRS; ++j) fathers[j] = j;
        std::shuffle(fathers.begin(), fathers.end(), rng);
        for (int j = 0; j < 4; ++j) fathers[j] = fathers[j + 4];
        for (int i = 0; i < N; ++i) {
            auto &q = (*to)[i];
            q.sib = fathers[i % PAIRS];
            const auto &f = (*from)[q.sib];
            const auto &m = (*from)[mothers[q.sib]];
            assert(f.sib != m.sib);
            q.gp[0] = f.sib;
            q.gp[1] = m.sib;
            q.h[0] = recombine(f.h[0], f.h[1], length, rng, xo_total);
            q.h[1] = recombine(m.h[0], m.h[1], length, rng, xo_total);
        }
        if (out && gen == gens - 1) {
            size_t before = out->size();
            if (!sample_pop(*to, *out, samp_rng)) {
                out->resize(before);
                ++retries;
                --gen;
                continue;
            }
        }
        std::swap(from, to);
    }
    if (from != &p) p = *from;
    return retries;
}

void paint_hap(const Hap &h, const double *u_morgan, int n_snps,
               const int8_t *founder_haps, int8_t *dst) {
    size_t idx = 0;
    for (int s = 0; s < n_snps; ++s) {
        double x = u_morgan[s];
        while (idx + 1 < h.size() && h[idx].end < x) ++idx;
        int32_t fh = h[idx].hap;
        dst[s] = founder_haps[static_cast<int64_t>(fh) * n_snps + s];
    }
}
} // namespace

// Simulates 4 provinces x 2 sister regions x 2 epochs (early=10 gen sister branch,
// late=110 gen continuing branch) -> 16 communities x 8 people = 128 diploids.
// Output ordering: communities 0..7 are early regions 0..7; communities 8..15 are late regions 0..7.
// init_haps: shape (4, 80, 2) int32 founder haplotype indices in [0, 2*n_founders).
// founder_haps: shape (2*n_founders, n_snps) int8 alleles in {0, 1}.
// out_gt: shape (128, 2, n_snps) int8.
extern "C" int simulate_chrom(uint64_t seed, double length_morgan, int n_snps,
                              const double *u_morgan, const int32_t *init_haps,
                              const int8_t *founder_haps, int8_t *out_gt,
                              int64_t *out_xo_total, int64_t *out_gametes) {
    RNG rng(seed), samp_rng(seed ^ 0xb85ad951d3e3ULL);
    int retries = 0;
    int64_t xo_total = 0;
    int64_t gametes = 0;

    std::vector<Adult> early_samples;
    std::vector<Adult> late_samples;
    early_samples.reserve(8 * SAMPLE);
    late_samples.reserve(8 * SAMPLE);

    for (int prov = 0; prov < 4; ++prov) {
        Pop base;
        for (int i = 0; i < N; ++i) {
            base[i].sib = i;
            base[i].gp[0] = -1;
            base[i].gp[1] = -1;
            int32_t h0 = init_haps[(prov * N + i) * 2 + 0];
            int32_t h1 = init_haps[(prov * N + i) * 2 + 1];
            base[i].h[0] = {{length_morgan, h0}};
            base[i].h[1] = {{length_morgan, h1}};
        }
        retries += advance(base, 6, length_morgan, rng, samp_rng, nullptr, xo_total);
        gametes += 6 * 2 * N;

        for (int sis = 0; sis < 2; ++sis) {
            Pop reg = base;
            retries += advance(reg, 12, length_morgan, rng, samp_rng, nullptr, xo_total);
            gametes += 12 * 2 * N;

            // Early sister branch: 10 generations
            Pop early_pop = reg;
            int r_e = advance(early_pop, 10, length_morgan, rng, samp_rng, &early_samples, xo_total);
            retries += r_e;
            gametes += (10 + r_e) * 2 * N;

            // Late continuing branch: 10 + 100 = 110 generations
            int r_l = advance(reg, 110, length_morgan, rng, samp_rng, &late_samples, xo_total);
            retries += r_l;
            gametes += (110 + r_l) * 2 * N;
        }
    }

    assert(early_samples.size() == 64 && late_samples.size() == 64);
    for (int i = 0; i < 64; ++i) {
        paint_hap(early_samples[i].h[0], u_morgan, n_snps, founder_haps,
                  out_gt + (static_cast<int64_t>(i) * 2 + 0) * n_snps);
        paint_hap(early_samples[i].h[1], u_morgan, n_snps, founder_haps,
                  out_gt + (static_cast<int64_t>(i) * 2 + 1) * n_snps);
        paint_hap(late_samples[i].h[0], u_morgan, n_snps, founder_haps,
                  out_gt + (static_cast<int64_t>(64 + i) * 2 + 0) * n_snps);
        paint_hap(late_samples[i].h[1], u_morgan, n_snps, founder_haps,
                  out_gt + (static_cast<int64_t>(64 + i) * 2 + 1) * n_snps);
    }
    *out_xo_total = xo_total;
    *out_gametes = gametes;
    return retries;
}
