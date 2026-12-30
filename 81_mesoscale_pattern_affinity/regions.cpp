// Study 81. Neutral transmission at the transversions in the Study 78 grid.
// Storage bit j is the called allele at marker j. No founder label reaches the
// score.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <random>

namespace {
using RNG = std::mt19937_64;
constexpr int N = 80, pairs = 40, words = 44, sites = 2801, sample = 16;
constexpr int steps[] = {20, 50, 100};
using Copy = std::array<uint64_t, words>;
struct Adult {
  Copy h[2];
  int sib;
  int grandparents[2]; // family codes of parents in the preceding generation
};
using Pop = std::array<Adult, N>;

struct Map {
  const double *pos;
  double length;
  std::array<int, 22> start;
  static constexpr int bins = 65536;
  std::array<int, bins + 1> next;
  Map(const double *p, const double *ends) : pos(p), length(ends[21]) {
    for (int i = 0; i < 22; ++i)
      start[i] = std::lower_bound(p, p + sites, i ? ends[i - 1] : 0.) - p;
    for (int i = 0, k = 0; i <= bins; ++i) {
      while (k < sites && p[k] < length * i / bins)
        ++k;
      next[i] = k;
    }
    assert(start[0] == 0 && next[bins] == sites);
  }
  void gamete(const Adult &parent, Copy &out, RNG &rng) const {
    // Flip the current mask from the next marker up to the end of its word.
    // Prefix XOR of the terminal bits then propagates parity to later words.
    Copy masks{};
    auto flip = [&](int j) { masks[j >> 6] ^= ~uint64_t(0) << (j & 63); };
    uint64_t bits = rng();
    for (int c = 0; c < 22; ++c)
      if ((bits >> c) & 1)
        flip(start[c]); // fair restart relative to previous
    std::exponential_distribution<double> jump(1.);
    for (double x = jump(rng); x < length; x += jump(rng)) {
      int k = next[int(x * bins / length)];
      while (k < sites && pos[k] < x)
        ++k;
      if (k < sites)
        flip(k);
    }
    uint64_t parity = 0;
    for (int j = 0; j < words; ++j) {
      auto mask = masks[j] ^ parity;
      out[j] = parent.h[0][j] ^ ((parent.h[0][j] ^ parent.h[1][j]) & mask);
      parity = uint64_t(0) - (mask >> 63);
    }
  }
};
bool observe(const Pop &p, uint64_t *dest, RNG &r) {
  std::array<int, N> ids;
  for (int i = 0; i < N; ++i)
    ids[i] = i;
  // Random greedy match on grandparent pairs, rejecting partial sets.
  for (int round = 0; round < 128; ++round) {
    std::shuffle(ids.begin(), ids.end(), r);
    bool used[pairs]{}, children[pairs]{};
    int n = 0;
    for (int i : ids) {
      const auto &a = p[i];
      int u = a.grandparents[0], v = a.grandparents[1];
      if (used[u] || used[v])
        continue;
      assert(!children[a.sib] && u != v);
      children[a.sib] = used[u] = used[v] = true;
      for (int k = 0; k < 2; ++k)
        std::copy(a.h[k].begin(), a.h[k].end(), dest + (2 * n + k) * words);
      if (++n == sample)
        return true;
    }
  }
  return false;
}
int advance(Pop &p, int n, const Map &map, RNG &r, RNG &sampling,
            uint64_t *out = nullptr) {
  int retries = 0;
  Pop temp;
  Pop *from = &p, *to = &temp;
  std::array<int, pairs> mothers, fathers;
  for (int j = 0; j < pairs; ++j)
    mothers[j] = j + pairs;
  for (int gen = 0; gen < n; ++gen) {
    bool valid;
    do {
      std::shuffle(mothers.begin(), mothers.end(), r);
      valid = true;
      for (int j = 0; j < pairs; ++j)
        if ((*from)[j].sib == (*from)[mothers[j]].sib) {
          valid = false;
          break;
        }
    } while (!valid);
    for (int j = 0; j < pairs; ++j)
      fathers[j] = j;
    std::shuffle(fathers.begin(), fathers.end(), r);
    for (int j = 0; j < 4; ++j)
      fathers[j] = fathers[j + 4];
    for (int i = 0; i < N; ++i) {
      auto &q = (*to)[i];
      q.sib = fathers[i % pairs];
      const auto &f = (*from)[q.sib], &m = (*from)[mothers[q.sib]];
      assert(f.sib != m.sib);
      q.grandparents[0] = f.sib;
      q.grandparents[1] = m.sib;
      map.gamete(f, q.h[0], r);
      map.gamete(m, q.h[1], r);
    }
    if (out && gen == n - 1 && !observe(*to, out, sampling)) {
      ++retries;
      --gen;
      continue;
    }
    std::swap(from, to);
  }
  if (from != &p)
    p = *from;
  return retries;
}
} // namespace

extern "C" int regions(uint64_t seed, int drift, const double *ends,
                       const double *pos, const uint64_t *init,
                       uint64_t *sampled) {
  static thread_local const Map map(pos, ends);
  RNG r(seed), sampling(seed ^ 0xb85ad951d3e3ULL);
  int retries = 0;
  auto destination = [&](int t, int slot) {
    return sampled + (t * 28 + slot) * sample * 2 * words;
  };
  for (int side = 0; side < 2; ++side)
    for (int province = 0; province < 2; ++province) {
      Pop base;
      for (int i = 0; i < N; ++i) {
        base[i].sib = i;
        base[i].grandparents[0] = base[i].grandparents[1] = -1;
        for (auto &h : base[i].h) {
          std::copy_n(init, words, h.begin());
          init += words;
        }
      }
      advance(base, 6, map, r, sampling);
      for (int j = 0; j < 4; ++j) {
        int id = 2 * province + (j % 2) + (j / 2) * 4;
        Pop region = base;
        advance(region, drift, map, r, sampling);
        if (side == 1 || id < 4) {
          Pop a = region;
          retries += advance(a, 10, map, r, sampling,
                             destination(0, side ? 12 + id : id));
        }
        if (side == 1 && id >= 4)
          continue;
        advance(region, 10, map, r, sampling);
        int age = 0;
        for (int g : {20, 40, 50, 100, 200}) {
          if (g == 200 && (side || id >= 4))
            break;
          uint64_t *out = nullptr;
          for (int t = 0; t < 3; ++t) {
            if (g == steps[t])
              out = destination(t, (side ? 20 : 4) + id);
            if (!side && id < 4 && g == 2 * steps[t])
              out = destination(t, 24 + id);
          }
          retries += advance(region, g - age, map, r, sampling, out);
          age = g;
          if (!side && id < 4 && g == 100)
            std::copy_n(out, sample * 2 * words, destination(1, 24 + id));
        }
      }
    }
  constexpr int stride = sample * 2 * words;
  for (int t = 1; t < 3; ++t) {
    std::copy_n(sampled, 4 * stride, sampled + t * 28 * stride);
    std::copy_n(sampled + 12 * stride, 8 * stride,
                sampled + (t * 28 + 12) * stride);
  }
  return retries;
}

// The transmission check uses one parent with distinguishable parental copies.
extern "C" void sample_gametes(uint64_t seed, int count, const double *ends,
                               const double *pos, uint64_t *dest) {
  Map map(pos, ends);
  Adult test{};
  test.h[1].fill(~uint64_t(0));
  RNG rng(seed);
  for (int i = 0; i < count; ++i) {
    Copy g;
    map.gamete(test, g, rng);
    std::copy(g.begin(), g.end(), dest + i * words);
  }
}
