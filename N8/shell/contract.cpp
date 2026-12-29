// Outward dyadic variable elimination for the interior spins.
// Each table key has bit 1 for a negative spin. Input scopes are sorted.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>
using W = std::uint64_t;
using U128 = __uint128_t;
using std::vector;
constexpr W P = 1703502150000ULL, U = W(1) << 40, ONE = W(1) << 62;
struct Ball {
  W l, h;
  int e;
}; // [l,h] * 2^e, ONE <= h < 2 ONE

inline Ball norm(W l, W h, int e) {
  if (h >= 2 * ONE)
    return {l >> 1, (h >> 1) + (h & 1), e + 1};
  return {l, h, e};
}
inline Ball times(Ball a, Ball b) {
  U128 lo = U128(a.l) * b.l, hi = U128(a.h) * b.h;
  int k = (hi >> 125) ? 63 : 62;
  return norm(W(lo >> k), W((hi + ((W(1) << k) - 1)) >> k), a.e + b.e + k);
}
inline Ball add(Ball a, Ball b) {
  if (a.e < b.e)
    std::swap(a, b);
  int k = a.e - b.e;
  W lo = k >= 64 ? 0 : b.l >> k;
  W hi = k >= 64 ? 1 : (b.h >> k) + ((b.h & ((W(1) << k) - 1)) != 0);
  return norm(a.l + lo, a.h + hi, a.e);
}
Ball bond_weight(int agreements, int differences) {
  Ball z = {ONE, ONE, -62};
  for (int i = 0; i < agreements + differences; ++i) {
    W v = (i < agreements ? P : U) << 22;
    z = times(z, Ball{v, v, -22});
  }
  return z;
}
using Scope = U128;
int pop(Scope x) {
  return __builtin_popcountll(W(x)) + __builtin_popcountll(W(x >> 64));
}
struct Factor {
  Scope scope;
  vector<Ball> value;
};
struct Input {
  int id;
  vector<int> sub;
};
struct Step {
  int id;
  vector<Input> in;
};
int size_of(Scope scope) { return 1 << pop(scope); }
int project(Scope mask, Scope scope) {
  int z = 0;
  for (int i = 0; scope; ++i, scope &= scope - 1)
    if (mask & (scope & -scope))
      z |= 1 << i;
  return z;
}
Scope expand(int bits, Scope scope) {
  Scope z = 0;
  for (; scope; scope &= scope - 1, bits >>= 1)
    if (bits & 1)
      z |= scope & -scope;
  return z;
}
int main() {
  int n, m, nwords, mode, ne;
  if (!(std::cin >> n >> m >> nwords >> mode >> ne))
    return 1;
  assert(n > 0 && n <= 104 && m >= 0 && m <= 102 && (mode == 0 || mode == 1));
  vector<int> pins(n), order(n);
  vector<Factor> f;
  vector<int> live;
  auto create = [&](Scope scope) {
    assert(pop(scope) <= 20);
    live.push_back(int(f.size()));
    f.push_back({scope, vector<Ball>(size_of(scope))});
    return int(f.size()) - 1;
  };
  for (int i = 0; i < n; ++i) {
    std::cin >> pins[i];
    create(Scope(1) << i);
  }
  for (int j = 0; j < m; ++j) {
    W l, h;
    std::cin >> l >> h;
    Scope scope = l | (Scope(h) << 64);
    int d = pop(scope), extra = mode ? (6 - d) : 0;
    assert(d >= 1 && d <= 3 && scope < (Scope(1) << n));
    int id = create(scope);
    for (int t = 0; t < size_of(scope); ++t) {
      int k = __builtin_popcount(t);
      f[id].value[t] =
          add(bond_weight(d - k + extra, k), bond_weight(k, d - k + extra));
    }
  }
  for (int j = 0; j < ne; ++j) {
    int u, v;
    std::cin >> u >> v;
    assert(0 <= u && u < v && v < n);
    int id = create((Scope(1) << u) | (Scope(1) << v));
    for (int t = 0; t < 4; ++t) {
      bool same = (t == 0 || t == 3);
      f[id].value[t] = bond_weight(same, !same);
    }
  }
  Scope seen = 0;
  vector<Step> steps;
  for (int &v : order) {
    std::cin >> v;
    assert(0 <= v && v < n && !(seen & (Scope(1) << v)));
    Scope bit = Scope(1) << v, scope = 0;
    seen |= bit;
    vector<int> use, keep;
    for (int j : live) {
      if (f[j].scope & bit) {
        scope |= f[j].scope;
        use.push_back(j);
      } else
        keep.push_back(j);
    }
    assert(!use.empty());
    live = keep;
    Scope out = scope ^ bit;
    Step s{create(out), {}};
    for (int j : use) {
      vector<int> sub;
      for (int t = 0; t < size_of(out); ++t) {
        Scope q = expand(t, out);
        sub.push_back(project(q, f[j].scope));
        sub.push_back(project(q | bit, f[j].scope));
      }
      s.in.push_back({j, std::move(sub)});
    }
    steps.push_back(std::move(s));
  }
  for (int j : live)
    assert(f[j].scope == 0);
  Ball pin[4][4];
  for (int d = 0; d <= 3; ++d)
    for (int k = 0; k <= d; ++k)
      pin[d][k] = bond_weight(d - k, k);
  for (int z = 0; z < nwords; ++z) {
    int word;
    std::cin >> word;
    assert(std::cin && word >= 0 && word < (1 << 18));
    for (int i = 0; i < n; ++i) {
      int d = __builtin_popcount(pins[i]),
          k = __builtin_popcount(pins[i] & word);
      assert(0 <= d && d <= 3);
      f[i].value[0] = pin[d][k];
      f[i].value[1] = pin[d][d - k];
    }
    for (const auto &s : steps) {
      auto &a = f[s.id].value;
      auto &first = s.in.front();
      for (int i = 0; i < int(a.size()); ++i) {
        Ball x = f[first.id].value[first.sub[2 * i]],
             y = f[first.id].value[first.sub[2 * i + 1]];
        for (int j = 1; j < int(s.in.size()); ++j) {
          const auto &k = s.in[j];
          x = times(x, f[k.id].value[k.sub[2 * i]]);
          y = times(y, f[k.id].value[k.sub[2 * i + 1]]);
        }
        a[i] = add(x, y);
      }
    }
    Ball total = {ONE, ONE, -62};
    for (int j : live)
      total = times(total, f[j].value[0]);
    assert(total.l > 0 && total.l <= total.h && ONE <= total.h &&
           total.h < 2 * ONE);
    std::cout << word << ' ' << total.l << ' ' << total.h << ' ' << total.e
              << '\n';
  }
}
