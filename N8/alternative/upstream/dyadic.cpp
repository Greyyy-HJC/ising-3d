// Positive dyadics, rounded down, for contraction of Ising comparison graphs.
// Compile with -O3 -std=c++17. Inputs are checked plans from integer.py.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <memory>
#include <vector>

using Word = std::uint64_t;
using Wide = unsigned __int128;
using Table = std::vector<Word>;
using Ptr = std::shared_ptr<Table>;
constexpr Word one = Word(1) << 52;
constexpr Word high = ~(one - 1);

inline Word mant(Word a) { return one | (a & (one-1)); }

inline Word pack(Word h, Word t) {
    // At most one normalization shift is needed.
    return h + ((t >= 2*one) ? (t >> 1) : (t-one));
}

inline Word multiply(Word a, Word b) {
    Word t = Word((Wide(mant(a))*mant(b)) >> 52);
    return pack((a & high) + (b & high), t);
}

inline Word add(Word a, Word b) {
    Word x = std::max(a,b), y = std::min(a,b);
    unsigned shift = unsigned((x >> 52) - (y >> 52));
    return pack(x & high, mant(x) + (mant(y) >> std::min(shift, 63u)));
}

struct Offsets { int l, r; };

std::vector<Offsets> expand(int n) {
    std::vector<Offsets> out(1, {0,0});
    for (int i=0; i<n; ++i) {
        int l,r;
        std::cin >> l >> r;
        assert(l >= 0 && r >= 0);
        out.resize(2<<i);
        for (int j=0; j<(1<<i); ++j) {
            out[j+(1<<i)] = {out[j].l+l, out[j].r+r};
        }
    }
    return out;
}

struct Node {
    int a, b, pins, size, sign, last = -1;
    bool cache;
    Ptr saved;
    std::vector<Offsets> lo, hi, delta;
};
std::vector<Node> plan;
Word ratio;

template<bool product>
void contract(const Node &v, const Word* x, const Word* y, Word* out) {
    const auto &d = v.delta;
    int idx=0;
    for (auto h: v.hi) {
        for (auto l: v.lo) {
            auto X = x + h.l + l.l;
            auto Y = y + h.r + l.r;
            Word acc = product ? multiply(X[0],Y[0]) : X[0];
            for (std::size_t j=1; j<d.size(); ++j) {
                Word term = product ? multiply(X[d[j].l],Y[d[j].r]) : X[d[j].l];
                acc = add(acc,term);
            }
            out[idx++] = acc;
        }
    }
    assert(idx == v.size);
}

Ptr evaluate(int i, int bits) {
    Node &v=plan[i];
    int key = v.pins & bits;
    if (v.last == key) return v.saved;
    if (v.cache) v.saved.reset();
    if (v.a == -1) {
        int s = v.sign ^ __builtin_parity(unsigned(key));
        auto t=std::make_shared<Table>(v.size);
        for (int k=0; k<v.size; ++k)
            (*t)[k]=(__builtin_parity(unsigned(k)) == s) ? ratio : 0;
        return t;
    }
    auto x = evaluate(v.a,bits);
    auto y = v.b == -1 ? x : evaluate(v.b,bits);
    auto t = std::make_shared<Table>(v.size);
    if (v.b == -1) contract<false>(v,x->data(),y->data(),t->data());
    else contract<true>(v,x->data(),y->data(),t->data());
    if (v.cache) {
        v.last = key;
        v.saved = t;
    }
    return t;
}

int main() {
    std::ios::sync_with_stdio(false);
    int nodes, np;
    Word R;
    std::cin >> R >> nodes >> np;
    assert(R>(Word(1)<<40) && R<(Word(2)<<40));
    assert(nodes>0 && np>0 && np<=18);
    ratio=(R<<12)-one;
    std::vector<int> pins(np);
    for (auto &p:pins) std::cin >> p;
    plan.resize(nodes);
    for (int i=0; i<nodes; ++i) {
        auto &v=plan[i];
        int n,e;
        std::cin >> n >> e >> v.a >> v.b >> v.pins >> v.sign >> v.cache;
        assert(std::cin && n>=0 && n<=24 && e>=0 && e<=4);
        v.size = 1<<n;
        if (v.a==-1) continue;
        assert(v.a>=0 && v.a<i && v.b>=-1 && v.b<i);
        v.lo=expand(std::min(n,10));
        v.hi=expand(std::max(0,n-10));
        v.delta=expand(e);
        assert(std::cin);
        auto l=v.lo.back(), h=v.hi.back(), d=v.delta.back();
        assert(l.l+h.l+d.l+1 == plan[v.a].size);
        assert(l.r+h.r+d.r+1 == (v.b<0 ? 1 : plan[v.b].size));
    }
    int bits=0;
    for (int j=0; j<(1<<(np-1)); ++j) {
        if(j) bits ^= 1<<pins[__builtin_ctz(unsigned(j))];
        auto out=evaluate(nodes-1,bits);
        std::cout << bits;
        for(auto x:*out) std::cout << ' ' << x;
        std::cout << '\n';
    }
}
