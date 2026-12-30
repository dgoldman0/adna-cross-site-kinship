// Sample covariances of signed alleles and signed two-marker products.
// Each word holds one column of up to 16 complete copies or sparse observations.
#include <array>
#include <cassert>
#include <cstdint>
#include <random>
#include <vector>

namespace {
using Word = uint32_t;
int count(Word x) { return __builtin_popcount(x); }

struct Field {
    Word valid, positive;
    Field product(Field b) const {
        Word both = valid & b.valid;
        return {both, ~(positive ^ b.positive) & both};
    }
    void write(Field other, float *dst, int stride) const {
        Word both = valid & other.valid;
        int n = count(both);
        int xy = count(positive & other.positive);
        int x = count(positive & both), y = count(other.positive & both);
        dst[0] = n < 3 ? 0.f : 4.f * (n * xy - x * y) / (n * (n - 1));
        dst[stride] = n < 3 ? 0.f : 1.f;
    }
};

Field field(const int8_t *data, int n, int mode, std::mt19937 &rng) {
    Word valid = 0, bits = 0;
    for (int i = 0; i < n; ++i) {
        valid |= Word(data[i] >= 0) << i;
        bits |= Word(data[i] > 0) << i;
    }
    Word orig = bits;
    if (mode == 1) {
        // Choose a uniform subset of the observed slots with the original number of ones.
        Word left = valid;
        bits = 0;
        for (int k = count(orig); k; --k) {
            int j = std::uniform_int_distribution<int>(0, count(left)-1)(rng);
            Word t = left;
            while (j--) t &= t-1;
            Word bit = t & -t;
            bits |= bit;
            left ^= bit;
        }
    } else if (mode == 2) {
        assert(n % 2 == 0 && ((valid ^ (valid >> 1)) & 0x55555555u) == 0);
        Word exchange = (bits ^ (bits >> 1)) & rng() & 0x55555555u;
        bits ^= exchange | (exchange << 1);
        assert(((orig ^ bits) & 0x55555555u) == (((orig ^ bits) >> 1) & 0x55555555u));
    }
    assert(count(bits) == count(orig) && (bits & ~valid) == 0);
    return {valid, bits};
}
} // namespace

extern "C" void joint(int n, int m, int pairs, int mode, unsigned seed,
                      const int8_t *data, const int *atlas, float *out) {
    assert(n > 0 && n <= 16 && m >= 1536);
    std::mt19937 rng(seed);
    constexpr int base = 1536, tile = 256;
    int width = base + 3 * 25 * tile + pairs;
    std::vector<Field> row(m);
    std::array<std::array<Field, 5>, 512> blocks;
    // The 28 potential community samples are the same in all five layouts.
    for (int a = 0; a < 28; a++, out += 2 * width) {
        for (int v = 0; v < m; ++v, data += n)
            row[v] = field(data, n, mode, rng);
        for (int k = 0; k < 512; ++k) {
            auto &b = blocks[k];
            for (int i = 0; i < 3; ++i) b[i] = row[3*k + i];
            b[3] = b[0].product(b[1]);
            b[4] = b[0].product(b[2]);
            b[0].write(b[1], out + 3*k, width);
            b[0].write(b[2], out + 3*k + 1, width);
            b[1].write(b[2], out + 3*k + 2, width);
        }
        for (int t = 0; t < 3; ++t) {
            int stride = 1 << t;
            for (int w = 0; w < tile; ++w) {
                int l = 2*(w - w%stride) + w%stride;
                for (int i = 0; i < 5; ++i)
                    for (int j = 0; j < 5; ++j)
                        blocks[l][i].write(blocks[l+stride][j],
                            out + base + ((t*5+i)*5+j)*tile + w, width);
            }
        }
        for (int p = 0; p < pairs; ++p)
            row[atlas[2*p]].write(row[atlas[2*p+1]], out + width - pairs + p, width);
    }
}
