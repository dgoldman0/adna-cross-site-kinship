// Batched numerical form of Discovery backward-snowball-v1 for single-allele calls.
// The Python driver checks the score, decisions and tract gains against Discovery.
#include <algorithm>
#include <cmath>
#include <cstdint>
using Byte = uint8_t;

struct Scores {
    double n, nt, z, zt;
};

inline Scores compare(int m, const Byte *a, const Byte *b, const double *q, const double *tv) {
    double n = 0, nt = 0, s = 0, v = 0, st = 0, vt = 0;
#pragma omp simd reduction(+ : n, nt, s, v, st, vt)
    for (int k = 0; k < m; k++) {
        const double valid = double((a[k] < 3) & (b[k] < 3));
        const double d = (a[k] * 0.5 - q[k]) * valid;
        const double term = d * (b[k] * 0.5 - q[k]);
        const double var = d * d * q[k] * (1 - q[k]);
        n += valid;
        nt += valid * tv[k];
        s += term;
        v += var;
        st += tv[k] * term;
        vt += tv[k] * var;
    }
    return {n, nt, s / std::sqrt(std::max(v, 1e-15)), st / std::sqrt(std::max(vt, 1e-15))};
}

inline int threshold(Scores r) {
    if (r.n < 100 || r.nt < 20)
        return 0;
    return (r.z >= 3 && r.zt >= 2) ? 2 : 1;
}

inline double gain(int m, const Byte *a, const Byte *b, const double *q, const double *tv,
                   const double *cm, bool only_tv) {
    double state = .015, ll = 0, last = 0;
    bool first = true;
    for (int k = 0; k < m; k++) {
        if (a[k] == 3 || b[k] == 3 || (only_tv && !tv[k]))
            continue;
        if (!first) {
            double gap = cm[k] - last;
            state = (1 - state) * (1 - std::exp(-.004 * gap)) + state * std::exp(-.08 * gap);
        }
        // Both historical samples are observed pseudo-haploid 0/2.
        const double e = a[k] ? 1 - q[k] : q[k];
        double lr = a[k] != b[k] ? .75 : (1 - .75 * e) / (1 - e);
        double scale = 1 - state + lr * state;
        state = lr * state / scale;
        ll += std::log(scale);
        last = cm[k];
        first = false;
    }
    return ll;
}

extern "C" void evaluate(int n, int sites, int split, const Byte *calls, const double *q,
                         const double *tv, const double *cm, const int *pairs, double *results) {
    for (int i = 0; i < n; i++) {
        const Byte *a = calls + size_t(pairs[2 * i]) * sites;
        const Byte *b = calls + size_t(pairs[2 * i + 1]) * sites;
        double *r = results + size_t(9) * i;
        const Scores x = compare(sites, a, b, q, tv);
        r[0] = threshold(x);
        r[1] = x.n;
        r[2] = x.nt;
        r[3] = x.z;
        r[4] = x.zt;
        if (r[0] != 2)
            continue;
        r[5] = compare(split, a, b, q, tv).z;
        r[6] = compare(sites - split, a + split, b + split, q + split, tv + split).z;
        if (std::min(r[5], r[6]) <= 0)
            continue;
        r[0] = 3;
        r[7] = gain(sites, a, b, q, tv, cm, false);
        r[8] = gain(sites, a, b, q, tv, cm, true);
        if (std::min(r[7], r[8]) > 0)
            r[0] = 4;
    }
}

// A row is one eligible opportunity and its 40 fixed intermediate assignments.
// Preserve dependence across windows by reusing the same assignment by person.
extern "C" void exchange(int n, int sites, const Byte *calls, const double *q, const double *tv,
                         const int *pairs, const int *swaps, int *out) {
    for (int i = 0; i < n; i++) {
        const Byte *b = calls + size_t(pairs[2 * i + 1]) * sites;
        const int *block = swaps + 40 * pairs[2 * i];
        for (int draw = 0; draw < 40; draw++) {
            const auto z = compare(sites, calls + size_t(block[draw]) * sites, b, q, tv);
            const int stage = threshold(z);
            out[2 * draw] += stage > 0;
            out[2 * draw + 1] += stage > 1;
        }
    }
}
