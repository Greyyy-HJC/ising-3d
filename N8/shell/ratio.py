"""Signwise comparison of the numerator and restoration weight in the cubically averaged character basis."""
import math
from fractions import Fraction as F
from pathlib import Path
import runpy

import numpy as np

if not __debug__:
    raise SystemExit("Assertions required")
ROOT = Path(__file__).resolve().parent
old = runpy.run_path(str(ROOT.parent / "check.py"))
P, U, M, B, H = [old[k] for k in ("P", "U", "M", "B", "H")]
N = 1 << 18


def walsh(a):
    a = a.copy()
    assert a.shape == (N,) and a.dtype == object
    for j in range(18):
        rows = a.reshape(-1, 2, 1 << j)
        d = rows[:, 0] - rows[:, 1]
        rows[:, 0] += rows[:, 1]
        rows[:, 1] = d
    return a


def restoration(states, ix):
    v = np.zeros(len(states), dtype=object)
    table = np.array([P**j * U**(6-j) + U**j * P**(6-j) for j in range(7)], dtype=object)
    for central in (0, 1):
        w = np.ones(len(states), dtype=object)
        for x in old["C"][1:]:
            m = sum(1 << i for i, y in enumerate(old["S"]) if old["adj"](x, y))
            assert m.bit_count() == 5
            w *= table[central + np.bitwise_count(states & m)]
        v += w
    transformed = walsh(v[ix])
    assert min(transformed) >= 0 and sum(transformed) == N * v[0]
    assert np.all(transformed == transformed[states][ix])
    return transformed[states], 128 * (P*U)**18 * N


def moments(states, ix, lo, hi, upper):
    assert min(lo) > 0 and min(hi-lo) >= 0
    # Character sums on the centers, plus one common absolute error.
    center = walsh((lo+hi)[ix])[states]
    error = sum((hi-lo)[ix])
    if upper:
        out = np.minimum(center[0]-error, center+error)
        den = center[0]-error
    else:
        out = np.maximum(0, center-error)
        den = center[0]+error
    assert den > 0 and min(out) >= 0
    out[0] = den
    return out, den


def compare(states, ix, sizes, free, pinned):
    assert len(states) == 6456 and len(ix) == N and states[0] == 0
    q = np.zeros(len(states), dtype=object)
    rows = old["even_rows"]()
    assert len(rows) == 281
    for mask, wt in rows:
        assert 0 < mask < N and mask.bit_count() % 2 == 0 and wt >= 0
        q[ix[mask]] += wt
    z, scale = restoration(states, ix)
    z *= sizes
    l, dl = moments(states, ix, *free, upper=False)
    h, dh = moments(states, ix, *pinned, upper=True)
    assert min(h*dl-l*dh) >= 0
    even = (np.bitwise_count(states) % 2) == 0
    assert np.all(z[~even] == 0) and np.all(q[~even] == 0)
    l, h = l*dh, h*dl
    q, z = q*scale, z*M
    # Maximize the ratio floor by a sign-consistent choice of box vertex.
    bound = F(sum(q*l), sum(z*h))
    print("separate floor", int(bound*10**8))
    for step in range(20):
        margin = q*bound.denominator - z*bound.numerator
        x = np.where(margin >= 0, l, h)
        trial = F(sum(q*x), sum(z*x))
        assert trial >= bound
        if trial == bound:
            break
        bound = trial
    else:
        raise ValueError("no sign-consistent vertex")
    print("steps", step, "positive", int(sum(margin > 0)), "negative", int(sum(margin < 0)))
    print("combined floor", int(bound*10**8))
    target = F("314168.43203175")
    assert bound > target
    w = q*target.denominator - z*target.numerator
    assert sum(np.minimum(w*l, w*h)) > 0
    assert (sum(w>0), sum(w<0)) == (280, 2956)
    H1 = H - target
    scale = 10**15
    c = 3*B-H1-F(math.isqrt(int(8*B*(B-H1)*scale**2)), scale)
    assert 0 < H1 < B and c > 1 and (H1+B+c)**2 <= 8*B*c
    t = F(P-U, P+U)
    beta = sum(t**j / j for j in range(1,32,2)) + 1/(6*c) + 1/(36*c*c)
    print("beta floor", int(beta * 10**21))
    lower, upper = F("0.2189100927886391"), F("0.22400772")
    assert lower < beta < upper and upper-lower == F("0.0050976272113609")
    assert lower-F("0.2189100915113876") == F("0.0000000012772515")
    print("interval 0.2189100927886391 < beta_c < 0.22400772")
    print("width 0.0050976272113609")
    return bound, beta


if __name__ == "__main__":
    stars = runpy.run_path(str(ROOT / "check_stars.py"))
    assert old["S"] == stars["S"]
    assert old["even_rows"]() == stars["shell_rows"](ROOT.parent)
    states, ix, sizes = stars["orbits"]()
    free, pinned = (stars["read_masses"](ROOT / f"mass{j}.txt", states) for j in range(2))
    compare(states, ix, sizes, free, pinned)
