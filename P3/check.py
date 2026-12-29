"""Deterministic finite tests for the three-visit note. Standard Python only."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def exact_graph(n, edges):
    # Edge (u,v,p,q) means exp(K)=p/q. Label vertices by single-bit masks.
    sites = tuple(1 << i for i in range(n))
    full = (1 << n) - 1
    bonds = [(sites[i] | sites[j], p, q) for i, j, p, q in edges]
    tables = {}

    def spins(kept):
        if kept not in tables:
            table = [0] * (1 << n)
            for plus in range(1 << n):
                w = prod(p*p if (plus & uv).bit_count() != 1 else q*q
                         for uv, p, q in bonds if (uv & kept) == uv)
                for mask in range(1 << n):
                    table[mask] += (-w if (plus & mask).bit_count() % 2 else w)
            tables[kept] = [F(v, table[0]) for v in table]
        return tables[kept]

    g = spins(full)

    def J(a, b, u, v):
        return (g[a ^ b]*g[u ^ v]+g[a ^ u]*g[b ^ v]+g[a ^ v]*g[b ^ u]
                - g[a ^ b ^ u ^ v])/2

    # Two currents, no truncation. The five bins are empty, occupied even-even,
    # odd-even, even-odd, odd-odd. Remove one common denominator per bond.
    bins = []
    for uv, p, q in bonds:
        c, s, den = p*p+q*q, p*p-q*q, 2*p*q
        bins.append(((0, 0, 0, den**2), (0, 0, uv, c*c-den**2),
                     (uv, 0, uv, s*c), (0, uv, uv, s*c), (uv, uv, uv, s*s)))
    masses = {(a, b): Counter() for a, b in product(sites, repeat=2)}
    for config in product(*bins):
        boundary = vacuum = 0
        weight = 1
        for x, y, _, w in config:
            boundary ^= x
            vacuum ^= y
            weight *= w
        if vacuum or boundary.bit_count() > 2 or not weight:
            continue
        for a in sites:
            b = a ^ boundary
            if b not in sites:
                continue
            cluster = a
            while True:
                old = cluster
                for _, _, uv, _ in config:
                    if uv & cluster:
                        cluster |= uv
                if old == cluster:
                    break
            check(cluster & b, 'disconnected sources')
            masses[a, b][cluster] += weight
    norm = sum(masses[sites[0], sites[0]].values())
    mu = {key: [(C, F(w, norm)) for C, w in row.items()] for key, row in masses.items()}
    for (a, b), row in mu.items():
        check(sum(w for _, w in row) == g[a ^ b], 'currents versus spins')
        for u, v in product(sites, repeat=2):
            loss = [(C, w, g[u ^ v]-(0 if C & (u | v) else spins(full ^ C)[u ^ v]))
                    for C, w in row]
            check(sum(w for C, w in row if C & u) == g[a ^ u]*g[b ^ u], 'one visit')
            check(sum(w*d for C, w, d in loss) == J(a, b, u, v), 'deletion loss')
            check(sum(w*(int(bool(C & u and C & v))+d*d) for C, w, d in loss)
                  == g[u ^ v]*(g[a ^ u]*g[b ^ v]+g[a ^ v]*g[b ^ u]), 'two visits')
    missed_exterior = 0
    for a, b, u, v, w in product(sites, repeat=5):
        target = g[a ^ u ^ v ^ w] * g[b ^ u ^ v ^ w]
        inside = exterior = loss = erased = 0
        for C, mass in mu[a, b]:
            def restricted(i, j):
                return 0 if C & (i | j) else spins(full ^ C)[i ^ j]
            if C & u:
                loss += mass * (g[v ^ w] - restricted(v, w))
            erased += mass * restricted(u, v) * restricted(u, w)
            if C & u and C & v and C & w:
                inside += mass
            for i, j, k in ((u, v, w), (v, w, u), (w, u, v)):
                if C & i and not (C & (j | k)):
                    exterior += mass*spins(full ^ C)[j ^ k]**2
        check(target == inside + exterior, 'three visits including coincidences')
        missed_exterior += target != inside
        p = max(g[a ^ i] for i in (u, v, w))
        q = max(g[b ^ i] for i in (u, v, w))
        x, y, z0 = g[u ^ v], g[u ^ w], g[v ^ w]
        check(loss <= x*g[a ^ b ^ u ^ w]+y*g[a ^ b ^ u ^ v]-2*erased, 'exterior subtraction')
        check(loss <= 4*p*q*(x+y), 'visit with loss')
        check(inside <= 18*p*q*(x*y+x*z0+y*z0), 'pointwise tree bound')
    check(missed_exterior > 0, 'negative control failed to detect dropped exterior')
    # Test (4) with a nonsymmetric, nonseparable test and every endpoint tuple.
    B = {(u, v): (u + 3*v + u*v) % 7 for u, v in product(sites, repeat=2)}
    z = {(C, D): sum(w for (u, v), w in B.items() if C & u and D & v)
         for C in range(1 << n) for D in range(1 << n)}
    for a, b, c, d in product(sites, repeat=4):
        left = sum(w*g[a ^ u]*g[d ^ v]*J(b, u, c, v) for (u, v), w in B.items())
        for p in (2, 3):
            total = sum(x*y*z[C, D]**p for i, j in ((b, c), (c, b))
                        for C, x in mu[a, i] for D, y in mu[j, d])
            check(left**p <= (2*J(a, b, c, d))**(p-1)*total, 'transport')
    print(f'n={n}, edges={len(edges)}, bins={5**len(edges)}, triples={n**5}, '
          f'transports={2*n**4}, failed controls as intended={missed_exterior}')


def constants():
    check(54*10**18 < 10**20 and 7050*30**2 <= 1000*10**6, 'third moment')
    check(1331**4 < 10**14 and 8*10**(68*3+40) < 10**260, 'first transport')
    check(2*24**16 > 25**16, 'geometric sum')
    check(41**3*10**12 + 27*64*64*25 + 64 + 1 < 10**24, 'second transport shells')
    for exponent, budget in [(184,310), (108,200)]:
        check(8*54**2*10**(3*exponent+2*24) < 10**(2*budget), 'second transport')
    # Only log10(2)<1/3 is needed for the very large powers.
    check(2**3 < 10, 'power of two')
    check(310+F(42*49,16*3)+F(9*693651,4) < 1561100, 'intermediate stop')
    check(200+F((42+768223)*49,16*3) < 1561100, 'no stop')
    check(1331 < 2*10**4 and 693651+4 < 1561100, 'immediate stop')
    check(4*7050**2*2**316*10**5 < 10**112, 'e')
    check(4*7050 < 10**5 and 3*1041100 >= 2*1561100+7*112+3*5, 'box coefficient')
    check(1+3+F(9,2)+F(27,6) > 10, 'log(10)<3')
    check(1041100*3+6 < 10**7 and 6*1041100+14+7 < 6247000, 'magnetic exponent')
    print('Scalar budgets passed. Conditional exponents D4=1561100, box=1041100, gaps=6247000.')


if __name__ == '__main__':
    constants()
    exact_graph(4, [(0,1,2,1), (1,2,4,3), (2,3,7,5), (0,3,8,7), (0,2,3,2)])
    exact_graph(5, [(0,1,5,4), (0,2,3,2), (1,3,7,6), (2,3,2,1), (3,4,6,5), (1,4,4,3)])
    print('Finite diagnostics passed. Analytic estimates and upstream inputs require review.')
