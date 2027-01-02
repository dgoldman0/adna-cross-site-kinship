#include "extend.cpp"

// Preserve all substitutions across loci and reuse the scoring kernel unchanged.
extern "C" void strict(int n, int sites, int split, const Byte *calls, const double *q,
                       const double *tv, const double *cm, const int *pairs, const int *swaps,
                       int *out) {
    double scores[9];
    for (int j = 0; j < n; j++) {
        const int *block = swaps + 40 * pairs[2 * j];
        int target = pairs[2 * j + 1];
        for (int draw = 0; draw < 40; draw++) {
            int one[2] = {block[draw], target};
            evaluate(1, sites, split, calls, q, tv, cm, one, scores);
            int status = int(scores[0]);
            out[3 * draw] += status > 0;
            out[3 * draw + 1] += status > 1;
            out[3 * draw + 2] += status == 4;
        }
    }
}
