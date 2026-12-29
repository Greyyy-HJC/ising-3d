"""Optional check with unbounded FLINT integers and NumPy object tensors."""

from pathlib import Path
from itertools import product
from functools import reduce
from operator import mul
import runpy
import numpy as np
from flint import fmpz
from math import gcd

root = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Assertions required")
ref = runpy.run_path(str(root / "check_stars.py"))
P, U = 1703502150000, 1 << 40
g = gcd(P, U)
p, q = fmpz(P // g), fmpz(U // g)


def l1(x):
    return sum(map(abs, x))


def ring(d):
    return sorted(x for x in product(range(-5, 6), repeat=3) if l1(x) == d)


def near(v):
    for j in range(3):
        for step in [-1, 1]:
            w = list(v)
            w[j] += step
            yield tuple(w)


S = ring(2)
sites = ring(3) + ring(4)


def exact(state, mode, order):
    entries = []
    edges = 0
    bond = np.asarray([[p, q], [q, p]], dtype=object)
    for i, v in enumerate(sites):
        for w in near(v):
            if w in S:
                entries.append(((i,), bond[(state >> S.index(w)) & 1]))
                edges += 1
            if w in sites and i < sites.index(w):
                entries.append(((i, sites.index(w)), bond))
                edges += 1
    for v in ring(5):
        nb = tuple(sorted(sites.index(w) for w in near(v) if w in sites))
        d = len(nb)
        plus = np.array([p, q], dtype=object)
        power = reduce(np.multiply.outer, [plus] * d)
        pin = (6 - d) if mode else 0
        value = power * (p**pin) + np.flip(power) * (q**pin)
        entries.append((nb, value))
        edges += d + pin
    assert edges == (840 if mode else 474)
    for i in order:
        use = [e for e in entries if i in e[0]]
        entries = [e for e in entries if i not in e[0]]
        scope = tuple(sorted({j for e, _ in use for j in e}))
        aa = [x.reshape(tuple(2 if j in e else 1 for j in scope)) for e, x in use]
        x = reduce(mul, aa)
        value = np.asarray(np.sum(x, axis=scope.index(i)), dtype=object)
        entries.append((tuple(j for j in scope if j != i), value))
    assert all(not e for e, x in entries)
    return int(reduce(mul, [x.item() for e, x in entries])) * g**edges


if __name__ == "__main__":
    for mode in (0, 1):
        records = (root / f"mass{mode}.txt").read_text().splitlines()
        for idx in (0, 4567, -1):
            word, l, h, e = map(int, records[idx].split())
            v = exact(word, mode, ref["ALT_ORDER"])
            assert e >= 0 and l << e <= v <= h << e
            print(
                "exact tensor sum enclosed",
                mode,
                word,
                v.bit_length(),
                "bits",
                flush=True,
            )
