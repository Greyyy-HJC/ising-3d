// Transfer bound for a finite nearest-neighbour Ising cylinder.
// Compile with g++ -O3 -std=c++17. No floating-point operations.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using Word = std::uint64_t;
using Wide = __uint128_t;
constexpr Word P = 1703502150000ULL, U = Word(1) << 40;
constexpr int shift = 27;
static_assert(sizeof(unsigned long long) == sizeof(Word));

void print_integer(Wide x) {
    if (x >= 10) print_integer(x / 10);
    std::cout << int(x % 10);
}
struct Interval { Word lo, hi; };
using Table = std::vector<Interval>;

Word up(Wide x, Word y) { return Word((x + y - 1) / y); }

void transfer(Table& a, int n) {
    for (int j = 0; j < n; ++j) {
        int b = 1 << j;
        for (int i = 0; i < (1 << n); i += 2*b) {
            for (int k = i; k < i+b; ++k) {
                Interval x = a[k], y = a[k+b];
                a[k] = {Word((Wide(P)*x.lo + Wide(U)*y.lo)/(P+U)),
                        up(Wide(P)*x.hi + Wide(U)*y.hi, P+U)};
                a[k+b] = {Word((Wide(P)*y.lo + Wide(U)*x.lo)/(P+U)),
                          up(Wide(P)*y.hi + Wide(U)*x.hi, P+U)};
            }
        }
    }
}

void layer(Table& a, const std::vector<int>& edges) {
    Word mx = 0;
    for (int i = 0; i < int(a.size()); ++i) {
        int k = 0;
        for (int mask : edges) k += __builtin_parity(unsigned(i & mask));
        for (int t = 0; t < k; ++t) {
            a[i].lo = Word(Wide(a[i].lo)*U/P);
            a[i].hi = up(Wide(a[i].hi)*U, P);
        }
        mx = std::max(mx, a[i].hi);
    }
    assert(mx);
    int s = __builtin_clzll(mx);
    for (auto& x : a) {
        x.lo <<= s;
        x.hi <<= s;
    }
}

void cylinder(int w, int d, int depth, bool trim) {
    int idx[5][5] = {}, n = 0;
    std::vector<int> edges;
    for (int y = 0; y < d; ++y) {
        for (int x = 0; x < w; ++x) {
            if (trim && (x == 0 || x == w-1) && (y == 0 || y == d-1)) continue;
            int label = idx[x][y] = 1 << n++;
            if (x && idx[x-1][y]) edges.push_back(label | idx[x-1][y]);
            if (y && idx[x][y-1]) edges.push_back(label | idx[x][y-1]);
        }
    }
    int N = 1 << n, mark = idx[w/2][d/2];
    assert(mark && n <= 25 && edges.size() == unsigned(2*w*d-w-d-(trim?8:0)));
    Table a(N, {Word(1)<<63, Word(1)<<63});
    layer(a, edges);
    for (int z = 1; z < depth; ++z) {
        transfer(a,n);
        layer(a,edges);
    }
    Table b = a;
    for (int i = 0; i < N; ++i) if (i & mark) b[i] = {0,0};
    transfer(b,n);
    Wide pp_lo = 0, pm_hi = 0, pp_hi = 0, pm_lo = 0;
    for (int i = 0; i < N; ++i) {
        Wide l = (Wide(a[i].lo)*b[i].lo) >> shift;
        Wide h = (Wide(a[i].hi)*b[i].hi + ((Wide(1)<<shift)-1)) >> shift;
        if (i & mark) { pm_lo += l; pm_hi += h; }
        else         { pp_lo += l; pp_hi += h; }
    }
    std::cout << n << " " << edges.size() << " " << 2*depth;
    for (Wide x : {pp_lo, pm_hi, pp_hi, pm_lo}) { std::cout << " "; print_integer(x); }
    std::cout << std::endl;
}

int main() {
    cylinder(1,1,1,false);
    cylinder(2,1,1,false);
    cylinder(3,3,2,true);
    cylinder(5,5,6,true);
}
