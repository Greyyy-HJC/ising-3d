"""Exact finite checks of the marginal score and the strict-power recursion."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product

# A free two-by-two-by-two cube at exp(2K)=2. Pick u=(1,-1,0), unnormalized.
# Compute each atom mass and its derivative by differentiating the edge product.
# Compare against sums of the centered global contrast conditional on the atom.
vertices = list(range(8))
bonds = [(i, i ^ b, u) for b, u in ((1, 1), (2, -1), (4, 0))
         for i in vertices if i < i ^ b]
rows = []
for spins in product((-1, 1), repeat=8):
    weight, tangent, score = 1, 0, 0
    for x, y, u in bonds:
        p = spins[x]*spins[y]
        term = 1 + int(p > 0)
        tangent = term*(tangent + weight*u*p)
        weight *= term
        score += u*p
    rows.append((spins, weight, tangent, score))
Z = sum(a for _, a, _, _ in rows)
assert sum(b for _, _, b, _ in rows) == 0
assert sum(a*c for _, a, _, c in rows) == 0
full = sum(Q(a*c*c, Z) for _, a, _, c in rows)


def marginal(mask):
    mass, derivative, projected = [defaultdict(int) for _ in range(3)]
    for s, a, b, c in rows:
        atom = tuple(v for i, v in enumerate(s) if mask >> i & 1)
        mass[atom] += a
        derivative[atom] += b
        projected[atom] += a*c
    assert derivative == projected
    info = sum(Q(derivative[x]**2, Z*mass[x]) for x in mass)
    for x in mass:
        assert derivative[x] == derivative[tuple(-v for v in x)]
    return derivative, info


info = []
for mask in range(256):
    d, val = marginal(mask)
    info.append(val)
    if mask == 255:
        for x in d:
            swap = tuple(x[(i & 4) + 2*(i & 1) + ((i & 2) >> 1)] for i in vertices)
            assert d[x] == -d[swap]
assert info[0] == 0 < info[3] < info[255] == full
assert all(info[m] <= info[m | (1 << i)] for m in range(256) for i in vertices)
print("Cube: 256 masks, 6561 atoms, reversal and axis exchange checked.")
print("Fisher information for one edge and the whole cube:", info[3], full)

# Verify closure above one in the even bound for a family of rational inputs.
count = 0
for den in (3, 8, 50, 2000):
    q = 1 + Q(1, den)
    for initial in (4, 10, 1000, 10**6):
        d0 = Q(1, initial)
        d = d0
        j = 0
        while 2*d < (1+q)/2:
            theta = q/(q+2*d)
            new = q*(1-theta)
            assert d < new == 2*d*theta < q/2
            d = new
            j += 1
            assert 1/d == 2/q + (1/d0-2/q)/2**j
            count += 1
        assert 2*d > 1
print("Strict-power induction:", count, "exact steps for 16 starting pairs.")
