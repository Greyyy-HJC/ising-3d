"""Finite checks for the interpolation. No exponents or infinite limits are tested."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod

# A free path with exp(2K)=2. Test on a centered local bond.
# Compare two ways to get every projection: exact spin grouping and a bridge.
sites = tuple(range(11))
spins = list(product((-1, 1), repeat=len(sites)))
weight = [2**sum(a == b for a, b in zip(s, s[1:])) for s in spins]
normalizer = sum(weight)
assert normalizer == 2 * 3**10
t = F(1, 3)
depth = {3: 2, 5: 4, 7: 2}
zero = [F(0)] * len(spins)


def mean(v):
    return sum(w*a for w, a in zip(weight, v)) / normalizer


def project(v, x, r):
    rows = [s[:x-r] + s[x+r+1:] for s in spins]
    den, num = defaultdict(int), defaultdict(F)
    for key, w, a in zip(rows, weight, v):
        den[key] += w
        num[key] += w*a
    return [num[key]/den[key] for key in rows]


def add(vectors):
    return [sum(entries) for entries in zip(zero, *vectors)]


def diff(u, v):
    return [a-b for a, b in zip(u, v)]


def inner(u, v):
    return mean([a*b for a, b in zip(u, v)])


f = {}
for x, d in depth.items():
    local = f[x, 1] = [s[x]*s[x+1] - t for s in spins]
    assert mean(local) == 0
    for r in (2, 4):
        if r > d:
            continue
        observed = project(local, x, r)
        bridge = []
        for s in spins:
            sign = s[x-r-1]*s[x+r+1]
            bridge.append((t+sign*t**(2*r+1))/(1+sign*t**(2*r+2))-t)
        assert observed == bridge and mean(observed) == 0 and any(observed)
        assert project(f[x, r//2], x, r) == observed
        f[x, r] = observed
print("Free path: 2048 spin assignments, four exact nonzero bridge projections and towers.")

# All active centers are at distance <= 6r. Test (3) with a positive
# local weight depending on the inside and an exterior factor.
extracted = lost = F(0)
initial = add([f[x, 1] for x in depth])
for r in (1, 2):
    active = [x for x, d in depth.items() if d > r]
    jump = {x: diff(f[x, r], f[x, 2*r]) for x in active}
    for x in active:
        assert project(jump[x], x, 2*r) == zero
        outside = [4+s[0]*s[-1] for s in spins]
        local = [3+s[x]*s[x+1] for s in spins]
        tilted = [F(a*b) for a, b in zip(local, outside)]
        deleted = [w*j/a for w, j, a in zip(tilted, jump[x], local)]
        assert mean(deleted) == 0 and inner(tilted, jump[x]) != 0
    start = add([f[x, r] for x in active])
    end = add([f[x, 2*r] for x in active])
    mid = [(a+b)/2 for a, b in zip(start, end)]
    scalar = sum(inner(jump[x], mid) for x in active)
    assert scalar > 0 and 2*scalar == inner(start, start)-inner(end, end)
    # The derivative of half the variance plus the correction must vanish
    # except for the terminal products, even with unequal terminal radii.
    for coeff in ((-1, -1, -1), (F(1, 2), 0, 1)):
        c = dict(zip(depth, coeff))
        terminal = add([[c[y]*v for v in f[y, depth[y]]] for y in active])
        for a in (F(0), F(2, 5), F(1)):
            fine = [(1-a)*u+a*v for u, v in zip(start, end)]
            derivative = -inner(add(jump.values()), add([fine, terminal]))
            correction = sum(inner(jump[x], fine) for x in active)
            reverse = F(0)
            for y in active:
                boundary = (y-depth[y]-1, y+depth[y]+1)
                hits = [jump[x] for x in active if min(abs(x-z) for z in boundary) <= 2*r]
                reverse -= c[y]*inner(f[y, depth[y]], add(hits))
            assert derivative+correction == reverse
            assert (derivative-correction != reverse) == (correction != 0)
            if a != 1:
                assert correction != 0
    carry = add([f[x, 2*r] for x in active if depth[x] > 2*r])
    extracted += scalar
    lost += (inner(end, end)-inner(carry, carry))/2
assert lost != 0 and extracted+lost == inner(initial, initial)/2
print("Both scales: exact deletion, 12 derivative tests with wrong-sign controls, moving sets.")
print("Half variance =", extracted, "+", lost, "=", extracted+lost)

# A star with three axes, exp(2K_i)=2*(3/2)^(1,-1,0)_i.
# The square of the conditional affinity has a rational formula here
# since the change in the odds is an even power of 3/2.
for s in product((-1, 1), repeat=6):
    n = [s[i]+s[i+1] for i in (0, 2, 4)]
    b = n[0]-n[1]
    a = F(2)**sum(n)
    ratio = F(3, 2)**(b//2)
    z = a*ratio**2
    def center_odds(p):
        return prod(v**n_i for v, n_i in zip(p, n))
    assert z == center_odds((F(3), F(4, 3), F(2)))
    aff2 = (1+a*ratio)**2 / ((1+a)*(1+z))
    assert 1-aff2 == a*(1-ratio)**2 / ((1+a)*(1+z))
    assert (aff2 < 1) == (b != 0)
print("All 64 six-neighbor patterns: star odds and exact squared affinity passed.")
