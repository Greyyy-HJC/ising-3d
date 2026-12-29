"""Direct all-word modular test of both shell expectations. No orbit reduction or Walsh transform."""
from pathlib import Path
import runpy
import numpy as np
from itertools import product

here = Path(__file__).resolve().parent
base = runpy.run_path(str(here / "check.py"))
P, U, M = [base[x] for x in ("P", "U", "M")]
source = base["even_rows"]()
a, z = base["annulus"](), base["zlayer4"]()
points = list(product(range(-3, 4), repeat=3))
shell = lambda r: [x for x in points if sum(map(abs, x)) == r]
words = np.arange(1 << 18, dtype=np.uint32)
S = shell(2)
def count(x):
    y = np.zeros(len(words), dtype=np.int32)
    for j, v in enumerate(S):
        if sum(abs(b-c) for b, c in zip(x, v)) == 1:
            y += ((words >> j) & 1).astype(np.int32)
    return y
if S != base["S"]:
    raise ValueError("witness index order")
if sum(abs(int(w)) for _, w in source) >= 2**63:
    raise ArithmeticError("int64 coefficient budget")
signs = np.zeros(len(words), dtype=np.int64)
for mask, coeff in source:
    signs += coeff * (1 - 2*(np.bitwise_count(words & mask) % 2).astype(np.int64))
links = [(count(x), sum(i != 0 for i in x)) for x in shell(3)]
arms = [count(x) for x in shell(1)]
for mod in [998244353, 1000000007, 1000000009]:
    lists = {d: np.asarray([(P**j * U**(d-j) + U**j * P**(d-j)) % mod for j in range(d+1)],
                           dtype=np.int64) for d in (1, 2, 3, 6)}
    free = np.ones(len(words), dtype=np.int64)
    fixed = free.copy()
    for hits, degree in links:
        free = (free * lists[degree][hits]) % mod
        fixed = (fixed * lists[6][hits]) % mod
    core = np.zeros(len(words), dtype=np.int64)
    for central in range(2):
        value = np.ones(len(words), dtype=np.int64)
        for hits in arms:
            value = (value * lists[6][hits + central]) % mod
        core = (core + value) % mod
    def ratio_check(weights, vals, den, expected):
        n = int(((weights*(vals % mod)) % mod).sum())
        d = int(weights.sum()) * den
        if d % mod == 0 or (n*expected.denominator - d*expected.numerator) % mod:
            raise ArithmeticError(mod)
        return n*pow(d, -1, mod) % mod
    left = ratio_check(free, signs, M, a)
    right = ratio_check(fixed, core, 128*(P*U)**18, z)
    print(f'PASS {mod}  annulus={left}  layer4={right}  states={len(words)}')
