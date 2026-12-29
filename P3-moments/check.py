"""High odd visit moments. The exact enumerator is adapted from PC-90693 #13267."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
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
    # All multisets of marks, so coincidences are included. The component
    # imposes an inequality at odd order, not equality with the spin product.
    visits = strict = 0
    for order in (3, 5, 7):
        wick = prod(range(1, order+1, 2))**2
        for marks in combinations_with_replacement(sites, order):
            parity = union = 0
            for x in marks:
                parity ^= x
                union |= x
            pair_max = max(g[x ^ y] for x, y in combinations(marks, 2))
            rows = {a: max(g[a ^ x] for x in marks) for a in sites}
            for (a, b), row in mu.items():
                inside = sum(w for C, w in row if C & union == union)
                switched = g[a ^ parity] * g[b ^ parity]
                check(inside <= switched, 'odd switch')
                check(switched <= wick*rows[a]*rows[b]*pair_max**(order-1), 'odd Wick')
                visits += 1
                strict += inside < switched
    check(strict > 0, 'missing strict cases')
    # Nonsymmetric and nonseparable test for (5), every endpoint tuple.
    B = {(u, v): (u + 3*v + u*v) % 7 for u, v in product(sites, repeat=2)}
    z = {(C, D): sum(w for (u, v), w in B.items() if C & u and D & v)
         for C in range(1 << n) for D in range(1 << n)}
    for a, b, c, d in product(sites, repeat=4):
        left = sum(w*g[a ^ u]*g[d ^ v]*J(b, u, c, v) for (u, v), w in B.items())
        for p in (2, 3, 5, 7):
            total = sum(x*y*z[C, D]**p for i, j in ((b, c), (c, b))
                        for C, x in mu[a, i] for D, y in mu[j, d])
            check(left**p <= (2*J(a, b, c, d))**(p-1)*total, 'transport')
    print(f'vertices={n}, edges={len(edges)}, bins={5**len(edges)}, '
          f'odd switches={visits}, strict={strict}, transports={4*n**4}')


def geometric_cases():
    # In one lattice line, adjacent sites form pairs and nonpartners are
    # farther apart than the separation radius 1. Compute the ordered
    # separated sum for n=3 by choosing three different pairs.
    count = dense = 0
    for mass in product(range(4), repeat=6):
        cells = mass + (2,)*10
        total = sum(cells)
        separated = 6 * sum(prod(three) for three in combinations(cells, 3))
        if 9*max(cells) >= total:
            check(total**3 <= 3**6*sum(x**3 for x in cells), 'dense branch')
            dense += 1
        else:
            check(total**3 < 2*separated, 'separated branch')
        if 6*max(cells) >= total:
            check(total**3 <= 6**3*sum(x**3 for x in cells), 'dense sequential')
        else:
            check(total**3 <= 4*separated, 'dispersed sequential')
        count += 1
    check(0 < dense < count, 'both geometric cases needed')
    print(f'Geometric samples={count}, dense={dense}, dispersed={count-dense}')


def constants():
    n, D0 = 1001, 10**112
    q = F(n, n-1)
    alpha = F(49, 32)
    # Raise (3) to the 16th power and cancel D0**48. The larger
    # gamma gives the more expensive of our two instances.
    check(2*(3-alpha) == F(47, 16) > 2, 'center exponent')
    check(2**16 * n**(32*n) * 6**(48+n-1) <= D0**(n-1), 'contraction')
    # The sequential variant has the worst stated contraction at n=3.
    check(2*432*3*12**2 < 10**8 and 2*12 < 10**4, 'sequential contraction')
    check(1/(3-2*F(1)) == 1 and 1/(3-2*(3-alpha)) == 16, 'partition exponents')
    check(16*F(47, 16) == 47 and 6*q**2+53*q ==
          59+F(65,n-1)+F(6,(n-1)**2), 'polylogarithmic loss')
    check(2**3 < 10 and 42*2*alpha/3 < 43, 'D power')
    check(7050*10**2 <= 1000*10**6, 'local endpoint')
    wick = prod(range(1, n+1, 2))
    check(4*wick**2 <= 10**(252*n - (22+2*112)*(n-1)), 'local moment')
    check(252*n + 6 <= 260*n and 1331**4 <= 10**14, 'local transport inputs')
    check((2*27+14+2*260+1)*n <= 600*(n-1), 'local transport')
    check(10**6 >= 10**3 and 10**6 >= 8**2, 'center coefficient')
    check(2*252 <= 520 and wick**4 <= 10**(520*n), 'two center moments')
    check(520*n+(6+43+112*F(47,16))*(n-1)+1 <= 910*n, 'center moment')
    check((600+2*27+910+1)*n <= 1570*(n-1), 'second transport')
    check(2*alpha-4 == -F(15,16), 'shell exponent')
    check(53*10**44 + 26*16 + 1 <= 10**47, 'no-stop shell sum')
    check(16*10**(2*108+47+43) <= 10**310, 'no-stop transport')
    check(1570+693651*q*q < 697000, 'intermediate stop')
    check(310+F(42+768223,3) < 697000, 'no stop')
    check(693651+14 < 697000, 'immediate stop')
    check(4*7050**2*2**316*10**5 < 10**112, 'e')
    check(4*7050 < 10**5 and 3*465000 >= 2*697000+7*112+3*5, 'box coefficient')
    check(1+3+F(9,2)+F(27,6) > 10, 'log(10)<3')
    check(465000*3+6 < 10**7 and 6*465000+14+7 < 2790100, 'magnetic exponent')
    print(f'Contraction and budgets passed. n={n}, transport power={q*q}.')
    print('Conditional exponents D4=697000, box=465000, gaps=2790100.')


if __name__ == '__main__':
    constants()
    geometric_cases()
    exact_graph(4, [(0,1,2,1), (1,2,4,3), (2,3,7,5), (0,3,8,7), (0,2,3,2)])
    exact_graph(5, [(0,1,5,4), (0,2,3,2), (1,3,7,6), (2,3,2,1), (3,4,6,5), (1,4,4,3)])
    print('Finite diagnostics passed. Analytic estimates and upstream inputs require review.')
