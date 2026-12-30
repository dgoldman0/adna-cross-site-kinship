// Study 78. Continuous founder segments. Genetic distances in Morgans.
// A breakpoint is an exclusive upper endpoint. Concatenated chromosomes have
// independent initial choices even when the two starting labels happen to
// agree.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>
using RNG = std::mt19937_64;
struct Block {
  double end;
  short copy;
};
using Hap = std::vector<Block>;
using Order = std::array<int, 10>;
struct Adult {
  Hap h[2];
  int family;
  bool fromA;
};
using Pop = std::array<Adult, 20>;
struct Map {
  const double *ends;
  double length;
  void gamete(const Adult &a, Hap &child, RNG &r) const {
    child.reserve(a.h[0].size() + 64);
    size_t cursor[2] = {};
    double left = 0;
    auto bits = r();
    std::exponential_distribution<double> step(1.);
    double crossover = step(r);
    for (int c = 0; c < 22; ++c) {
      int b = (bits >> c) & 1;
      while (left < ends[c]) {
        const auto &source = a.h[b];
        auto &i = cursor[b];
        while (source[i].end <= left)
          ++i;
        const double right = std::min(crossover, ends[c]);
        while (true) {
          const auto &x = source[i];
          double to = std::min(x.end, right);
          if (!child.empty() && child.back().copy == x.copy)
            child.back().end = to;
          else
            child.push_back({to, x.copy});
          if (x.end >= right)
            break;
          ++i;
        }
        left = right;
        if (left == crossover) {
          crossover += step(r);
          b ^= 1;
        }
      }
    }
    assert(child.back().end == length);
  }
};

Order order(RNG &rng) {
  Order a = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
  std::shuffle(a.begin(), a.end(), rng);
  return a;
}
Pop advance(Pop pop, int steps, const Map &map, RNG &rng, bool small = false) {
  for (int gen = 0; gen < steps; ++gen) {
    Order w;
    bool ok;
    do {
      w = order(rng);
      ok = true;
      for (int j = 0; j < 10; ++j)
        if (pop[j].family == pop[10 + w[j]].family)
          ok = false;
    } while (!ok);
    auto fathers = order(rng);
    if (small && gen == 0) {
      // Non-emigrants in rows 0..6 and 10..16. One surplus adult retires.
      for (int j = 0; j < 7; ++j)
        w[j] = j;
      std::shuffle(w.begin(), w.begin() + 7, rng);
      fathers = {0, 1, 2, 3, 4, 5, 6, 0, 1, 2};
    } else
      fathers[0] = fathers[1];
    std::shuffle(fathers.begin(), fathers.end(), rng);
    Pop next;
    for (int j = 0; j < 20; ++j) {
      int f = fathers[j % 10], m = w[f] + 10;
      next[j].family = f;
      next[j].fromA = pop[f].fromA || pop[m].fromA;
      map.gamete(pop[f], next[j].h[0], rng);
      map.gamete(pop[m], next[j].h[1], rng);
    }
    pop = std::move(next);
  }
  return pop;
}
using Slots = std::array<int, 5>;
Slots slots(RNG &rng, int nm) {
  auto m = order(rng), f = order(rng);
  Slots s;
  for (int j = 0; j < 5; ++j)
    s[j] = j < nm ? m[j] : 10 + f[j - nm];
  return s;
}
Pop replace(Pop base, const Slots &to, const Pop &src, const Slots &from) {
  for (int j = 0; j < 5; ++j) {
    assert((to[j] < 10) == (from[j] < 10));
    base[to[j]] = src[from[j]];
    base[to[j]].family = 100 + src[from[j]].family;
  }
  return base;
}
Pop left_behind(const Pop &src, const Slots &taken) {
  Pop p = src;
  int place[] = {0, 10};
  for (int i = 0; i < 20; ++i)
    if (std::find(taken.begin(), taken.end(), i) == taken.end())
      p[place[i / 10]++] = src[i];
  for (int j = 0; j < 20; ++j)
    p[j].family = j;
  return p;
}

// Results per population: A ancestry, broad first source, descendants of A,
// and mean length between observed changes of source along a transmitted copy.
extern "C" void generate(uint64_t seed, int gap, const double *ends,
                         const double *pos, int markers, short *genes,
                         short *families, double *truth, int depth) {
  Map map{ends, ends[21]};
  RNG r(seed);
  auto founders = [&](int group) {
    Pop p;
    for (int i = 0; i < 20; ++i) {
      p[i].family = i;
      p[i].fromA = group == 0;
      for (int k = 0; k < 2; ++k)
        p[i].h[k] = {{map.length, short(40 * group + 2 * i + k)}};
    }
    return p;
  };
  auto export_pop = [&](int g, const Pop &p) {
    double a = 0, source = 0, n = 0;
    int switches = 0;
    for (int i = 0; i < 20; ++i) {
      families[g * 20 + i] = p[i].family;
      n += p[i].fromA;
      for (int k = 0; k < 2; ++k) {
        const auto &h = p[i].h[k];
        int j = 0;
        double last = 0;
        bool previous = false;
        int chr = 0;
        for (auto x : h) {
          int id = x.copy / 2;
          bool first = id < 40 || (id >= 120 && (id >= 140 || id % 10 < 5));
          a += (x.end - last) * (id < 20);
          source += (x.end - last) * first;
          while (chr < 21 && last > ends[chr])
            ++chr;
          if (last > 0 && last != ends[chr] && previous != first)
            ++switches;
          previous = first;
          last = x.end;
          while (j < markers && pos[j] < x.end) {
            genes[((g * 20 + i) * 2 + k) * markers + j] = x.copy;
            ++j;
          }
        }
        assert(j == markers);
      }
    }
    truth[4 * g] = a / (40 * map.length);
    truth[4 * g + 1] = source / (40 * map.length);
    truth[4 * g + 2] = n;
    truth[4 * g + 3] = 100 * 40 * map.length / (40 * 22 + switches);
  };
  auto A = founders(0), U = founders(1), b = founders(2), e = founders(3);
  auto d = founders(4), f = founders(5), c = founders(6), extra = founders(7);
  export_pop(0, A);
  int nm = 2 + (r() & 1);
  if (depth > 0) {
    auto local = advance(b, 20 - depth, map, r);
    auto donors = advance(A, 20 - depth, map, r);
    auto t = slots(r, nm), s = slots(r, nm);
    export_pop(1, advance(replace(local, t, donors, s), depth, map, r));
    return;
  }
  auto ma = slots(r, nm), mu = slots(r, 5 - nm);
  auto ta = slots(r, nm), tu = slots(r, 5 - nm);
  auto one = advance(replace(b, ta, A, ma), gap, map, r);
  auto two = advance(replace(e, tu, U, mu), gap, map, r);
  export_pop(1, one);
  export_pop(2, two);
  // The extra five men and five women use donor slots 0..4 and 10..14.
  Slots s1, s2;
  for (int j = 0; j < 5; ++j) {
    s1[j] = j < nm ? j : 10 + j - nm;
    s2[j] = j < 5 - nm ? nm + j : 10 + j;
  }
  auto td = slots(r, nm), tf = slots(r, 5 - nm);
  export_pop(3, advance(replace(d, td, extra, s1), gap, map, r));
  export_pop(4, advance(replace(f, tf, extra, s2), gap, map, r));
  auto pre = advance(c, gap, map, r);
  nm = 2 + (r() & 1);
  auto to = slots(r, nm);
  // Match parental slots and sibling partitions, so the two final pedigrees
  // have identical mating constraints and identical meioses outside the switch.
  auto from = slots(r, nm);
  Slots alt;
  do {
    alt = slots(r, nm);
    bool same = true;
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < i; ++j)
        if ((one[from[i]].family == one[from[j]].family) !=
            (two[alt[i]].family == two[alt[j]].family))
          same = false;
    if (same)
      break;
    from = slots(r, nm);
  } while (true);
  auto seed2 = r();
  auto finish = [&](int g, const Pop &in) {
    RNG matched(seed2);
    export_pop(g, advance(in, gap, map, matched));
  };
  finish(5, replace(pre, to, one, from));
  finish(6, replace(pre, to, two, alt));
  assert(truth[24] == 0 && truth[26] == 0);
  finish(7, pre);
  auto direct = advance(left_behind(A, ma), gap, map, r, true);
  auto related = advance(left_behind(U, mu), gap, map, r, true);
  finish(8, replace(pre, to, direct, slots(r, nm)));
  finish(9, replace(pre, to, related, slots(r, nm)));
  finish(10, related);
  export_pop(11, advance(b, gap, map, r));
  export_pop(12, advance(e, gap, map, r));
  export_pop(13, advance(d, gap, map, r));
  export_pop(14, advance(f, gap, map, r));
}
