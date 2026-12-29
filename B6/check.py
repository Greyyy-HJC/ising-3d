"""Exact finite checks for proof.md. Run with Python 3.10+ and assertions on."""
from fractions import Fraction as F
from itertools import product, permutations
from math import prod


def cube(d):
    vertices = list(product(range(2), repeat=d))
    edges = []
    for u in vertices:
        for a, bit in enumerate(u):
            if bit == 0:
                v = u[:a] + (1,) + u[a + 1:]
                edges.append((vertices.index(u), vertices.index(v), a))
    return vertices, edges


def components(n, edges, mask):
    labels = list(range(n))
    for k, (u, v, _) in enumerate(edges):
        if mask & (1 << k):
            a, b = labels[u], labels[v]
            labels = [a if c == b else c for c in labels]
    return labels


def spin_sum(n, edges, ds, drop=None):
    # tau_a=1/d_a. A common spin weight denominator cancels.
    z, s, p = 0, [0] * 3, [[0] * 3 for _ in range(3)]
    for sp in product((-1, 1), repeat=n):
        w, e = 1, [0] * 3
        for u, v, a in edges:
            val = sp[u] * sp[v]
            if a != drop:
                w *= ds[a] + val
            e[a] += val
        z += w
        for a in range(3):
            s[a] += w * e[a]
            for b in range(3):
                p[a][b] += w * e[a] * e[b]
    mean = [F(x, z) for x in s]
    cov = [[F(p[i][j], z) - mean[i] * mean[j] for j in range(3)]
           for i in range(3)]
    return mean, cov


def fk_and_spin():
    vertices, edges = cube(3)
    n = len(vertices)
    ds = (9, 15, 23)
    spin, _ = spin_sum(n, edges, ds)
    z, count = 0, [0] * 3
    no = [0] * 3
    nc = [[0] * 3 for _ in range(3)]
    for mask in range(1 << len(edges)):
        clusters = len(set(components(n, edges, mask)))
        w = 2 ** clusters
        c = [0] * 3
        for k, (_, _, a) in enumerate(edges):
            present = mask >> k & 1
            # ratio of open to closed edge factors = exp(2K)-1 = 2/(d-1)
            w *= 2 if present else ds[a] - 1
            c[a] += present
        z += w
        for i in range(3):
            count[i] += w * c[i]
            if c[i] == 0:
                no[i] += w
                for j in range(3):
                    nc[i][j] += w * c[j]
    for i in range(3):
        drop, _ = spin_sum(n, edges, ds, drop=i)
        for j in range(3):
            # FK derivative of OR divided by the no-open probability.
            fk = (ds[j] + 1) * (F(count[j], z) - F(nc[i][j], no[i]))
            check = 4 + spin[i] if i == j else spin[j] - drop[j]
            assert fk == check and fk > 0
    print("FK deletion test on the free cube: 4096 bond states, 256 spin states, 9 exact derivatives")


def bridge_and_spin():
    # A two-square ladder, every distinct pair of sources, no current cutoff.
    n = 6
    edges = [(0, 1, 0), (1, 2, 0), (3, 4, 0), (4, 5, 0),
             (0, 3, 1), (1, 4, 1), (2, 5, 1)]
    ds = (7, 13)
    parities = {}
    for mask in range(1 << len(edges)):
        boundary = 0
        w = F(1)
        for k, (u, v, a) in enumerate(edges):
            if mask >> k & 1:
                boundary ^= (1 << u) | (1 << v)
                w /= ds[a]
        parities.setdefault(boundary, []).append((mask, w))
    z0 = sum(w for _, w in parities[0])
    average = [F(0), F(0)]
    spdata = []
    for s in product((-1, 1), repeat=n):
        wt = prod(ds[a] + s[u] * s[v] for u, v, a in edges)
        e = [sum(s[u] * s[v] for u, v, a in edges if a == b) for b in range(2)]
        spdata.append((s, wt, e))
    for b in range(2):
        average[b] = F(sum(w * e[b] for _, w, e in spdata), sum(w for _, w, _ in spdata))
    for x in range(n):
        for y in range(x + 1, n):
            xy = (1 << x) | (1 << y)
            zxy = sum(w for _, w in parities[xy])
            bdiv = [F(0), F(0)]
            for p, wp in parities[xy]:
                for q, wq in parities[0]:
                    off = [k for k in range(len(edges)) if not ((p | q) >> k & 1)]
                    for draw in product((0, 1), repeat=len(off)):
                        support = p | q
                        weight = wp * wq / (zxy * z0)
                        # With both parities even, occupancy probability is tau^2.
                        for k, on in zip(off, draw):
                            support |= on << k
                            d = ds[edges[k][2]]
                            weight *= F(1 if on else d*d-1, d*d)
                        for k, (u, v, axis) in enumerate(edges):
                            if not (p >> k & 1) or q >> k & 1:
                                continue
                            comp = components(n, edges, support ^ (1 << k))
                            if comp[u] != comp[v]:
                                # Conditional single-copy probability divided by K.
                                d = ds[axis]
                                bdiv[axis] += weight * F(d*d-1, d)
            norm = sum(w * s[x] * s[y] for s, w, _ in spdata)
            for a in range(2):
                logder = F(sum(w * s[x] * s[y] * e[a] for s, w, e in spdata), norm) - average[a]
                assert logder == bdiv[a]
    print("Bridge identity on the ladder: 15 source pairs, 30 exact log derivatives, no multiplicity cutoff")


def step(x, a, s, L):
    y = list(x)
    y[a] = (y[a]+s) % L
    return tuple(y)


def paths(L, n, p=((0, 0, 0),)):
    if len(p) == n + 1:
        yield p
        return
    for a, s in product(range(3), (-1, 1)):
        z = step(p[-1], a, s, L)
        if z not in p:
            yield from paths(L, n, p+(z,))


def axes(p):
    return tuple(next(i for i in range(3) if x[i] != y[i]) for x, y in zip(p, p[1:]))


def plaquettes():
    short = list(paths(8, 3))
    for i, j in permutations(range(3), 2):
        end = step((0, 0, 0), i, 1, 8)
        assert sum(p[-1] == end and axes(p).count(j) == 2 for p in short) == 2
    print("Side-8 torus: two three-step detours for each of the 6 ordered axis pairs")


def marked():
    # Test the path-level inverse, including paths winding around a small torus.
    # Keep only clean translated vertices. Omit the step guard in a control run.
    total = collisions = 0
    for n in range(1, 6):
        seen, control = set(), set()
        for p in paths(4, n):
            a = axes(p)
            for r in range(n):
                if a[r] != 0:
                    continue
                guard = 1 not in a[max(0, r-2):r+3]
                for sign in (-1, 1):
                    u, v = (step(z, 1, sign, 4) for z in p[r:r+2])
                    if u in p or v in p:
                        continue
                    out = p[:r+1] + (u, v) + p[r+1:]
                    for mark in (r, r+2):
                        record = out, mark
                        collisions += record in control
                        control.add(record)
                        if guard:
                            assert record not in seen
                            seen.add(record)
        total += len(seen)
    assert collisions > 0
    print(f"Side-4 torus, path lengths 1 to 5: {total} distinct guarded marks, {collisions} unguarded collisions")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    fk_and_spin()
    bridge_and_spin()
    plaquettes()
    marked()
