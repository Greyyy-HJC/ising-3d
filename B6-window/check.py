"""Exact finite-cube identities and floating-point response checks.

Run with Python 3.10+ standard library. The periodic 2^3 graph has two bonds
per neighboring pair. This exercise tests algebra, not a decay exponent.
"""
from fractions import Fraction as F
from itertools import product
from math import exp, fsum, log, sqrt

N = 8
sites = range(N)
axes = (1, 2, 4)
states = list(product((-1, 1), repeat=N))
q = F(5, 4)
rows = [(1, -1, 0), (0, 1, -1), (1, 1, -2), (-2, 1, 1),
        (1, 0, -1), (0, -1, 1), (1, -2, 1), (-1, 1, 0)]
assert all(sum(row) == 0 for row in rows)


def energy(s, x, j):
    return s[x] * s[x ^ axes[j]]


def prox(s, x):
    return sum(rows[x][j]*energy(s, x, j) for j in range(3))


def base(s):
    return q**sum(energy(s, x, j) for j in range(3) for x in sites)


def expectation(w, v):
    return sum(a*b for a, b in zip(w, v))/sum(w)


def project(w, vals, observed):
    keys = [tuple(s[x] for x in observed) for s in states]
    mass, score = {}, {}
    for key, a, v in zip(keys, w, vals):
        mass[key] = mass.get(key, 0) + a
        score[key] = score.get(key, 0) + a*v
    return [score[k]/mass[k] for k in keys]


def diff(v, w):
    return [a-b for a, b in zip(v, w)]


def dot(v, w):
    return [a*b for a, b in zip(v, w)]


W = list(map(base, states))
D = [[prox(s, x) for s in states] for x in sites]
X = [sum(prox(s, x) for x in sites) for s in states]
assert all(expectation(W, v) == 0 for v in D)
for s, total in zip(states, X):
    assert total == sum((rows[x][j]+rows[x ^ mask][j])*energy(s, x, j)
                        for j, mask in enumerate(axes) for x in sites if x < (x ^ mask))
# The cube centered star has four sites. The opposite corner is at graph
# distance two from the star, so its perturbation is exterior measurable.
interior = {0, *axes}
outside = sorted(set(sites)-interior)
Y = [sum(prox(s, x) for x in sites if x != 7) for s in states]
assert len(set(diff(X, Y))) > 1
f = project(W, D[0], outside)
g = project(W, D[0], list(range(1, N)))
assert project(W, g, outside) == f
H = diff(D[0], f)
assert all(v == 0 for v in project(W, H, outside))
r = F(101, 100)
tilt = [w*r**x for w, x in zip(W, X)]
assert expectation(tilt, [h*r**(-y) for h, y in zip(H, Y)]) == 0
assert expectation(W, dot(H, X)) == expectation(W, dot(H, Y))
# Conditional independence for two separated single-site kernels.
guard = [x for x in sites if x not in (0, 7)]
for weights in (W, tilt):
    u, v = D[0], D[7]
    assert project(weights, dot(u, v), guard) == dot(
        project(weights, u, guard), project(weights, v, guard))
print('Rational enumeration passed for 256 states, inhomogeneous coupling,')
print('tower, exterior cancellation, and two separated conditional kernels.')
var = expectation(W, dot(X, X))
assert var == sum(expectation(W, dot(v, X)) for v in D)
print('Inhomogeneous second variation =', var)
print('t         |log mgf - t^2 Var/2|     gradient error norm')
p = [float(w / sum(W)) for w in W]
KX = [float(expectation(W, dot(v, X))) for v in D]
prev = None
for t in (0.02, 0.01, 0.005, 0.0025):
    wt = [a*exp(t*x) for a, x in zip(p, X)]
    total = fsum(wt)
    err = abs(log(total) - t*t*float(var)/2)
    grad = sqrt(fsum((fsum(dot(wt, v))/total - t*k)**2 for v, k in zip(D, KX)))
    print(f'{t:<9g} {err:22.12e}  {grad:22.12e}')
    if prev:
        assert err < prev[0]/5 and grad < prev[1]/3
    prev = err, grad
# A pair of opposite directional perturbations on a fixed star marginal.
U = [sum(energy(s, x, 0)-energy(s, x, 1) for x in sites) for s in states]
observed = sorted(interior)
score = project(W, U, observed)
fisher = expectation(W, dot(score, score))
assert 0 < fisher <= expectation(W, dot(U, U))
print('Projected Fisher information =', fisher)
keys = [tuple(s[x] for x in observed) for s in states]


def marginal(t):
    wt = [a*exp(t*u) for a, u in zip(p, U)]
    return {k: fsum(w for w, j in zip(wt, keys) if j == k)/fsum(wt)
            for k in sorted(set(keys))}


for t in (0.02, 0.01, 0.005, 0.0025):
    lo, hi = marginal(-t), marginal(t)
    hell = fsum((sqrt(hi[k])-sqrt(lo[k]))**2 for k in hi) / (t*t)
    print(f't={t:<8g} squared root-density contrast / t^2 = {hell:.10f}')
assert abs(hell/float(fisher) - 1) < 0.001
# Rational powers in the mixing variant, including endpoint equalities.
for delta in [F(j, 100) for j in range(1, 101)]:
    r = delta / 18
    eps = min(delta*(F(1, 4)-r), F(1, 4))
    assert eps - 3*r >= delta/36
    for eta in [F(j, 100) for j in range(1, 51)]:
        assert min(eta*r, eps/2-(F(3, 2)-eta)*r, eps-3*r, 1-6*r) >= eta*delta/18
print('All finite checks and 5,000 rational exponent budgets passed.')
