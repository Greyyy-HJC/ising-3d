"""Independent rational checks for bubble.md, using only the Python standard library.

Run python3 check_bubble.py.  Site numbering of the nonuniform ladder is

       0 -- 2 -- 4
       |    |    |
       1 -- 3 -- 5

All couplings are log(p/q).  The spin and current enumerators use different
integer weights and are compared before testing the identities.  These checks
test finite algebra, not the infinite-volume compactness argument.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import prod

if not __debug__:
    raise RuntimeError("Run without -O so that all equality checks execute.")

V = range(6)
ALL = (1 << len(V)) - 1
EDGES = ((0, 1), (0, 2), (1, 3), (2, 3), (2, 4), (3, 5), (4, 5))
PARAMS = ((3, 2), (5, 4), (4, 3), (6, 5), (7, 5), (3, 2), (5, 3))


def bit(x):
    return 1 << x


def marks(*sites):
    out = 0
    for i in sites:
        out ^= bit(i)
    return out


ENDS = tuple(marks(*edge) for edge in EDGES)


def subsets(mask):
    full = mask
    while mask:
        yield mask
        mask = (mask - 1) & full
    yield 0


def sign(bits):
    return (-1) ** bits.bit_count()


class Spins:
    """Exact free spin sums on the graph with vertices in mask retained."""

    def __init__(self, mask):
        self.mask = mask
        weights, fields = {}, {}
        # exp(K sigma_i sigma_j) scaled by pq gives p^2 or q^2.
        for s in subsets(mask):
            w = prod((p if sign(s & e) == 1 else q) ** 2
                     for e, (p, q) in zip(ENDS, PARAMS) if e & mask == e)
            weights[s] = w
            # Test field exp(sum log(i+2) sigma_i), scaled by prod(i+2).
            fields[s] = w * prod((i + 2) ** 2 for i in V if (mask ^ s) & bit(i))
        self.Z = sum(weights.values())
        self.mom = {b: F(sum(sign(s & b) * w for s, w in weights.items()), self.Z)
                    for b in subsets(mask)}
        self.field = {b: F(sum(sign(s & b) * w for s, w in fields.items()),
                           self.Z * prod(i + 2 for i in V if mask & bit(i)))
                      for b in subsets(mask)}
        self.pair = [[self.mom[marks(i, j)] if mask & bit(i) and mask & bit(j)
                      else F(0) for j in V] for i in V]

    @lru_cache(None)
    def J(self, a, b, c, d):
        if not all(self.mask & bit(i) for i in (a, b, c, d)):
            return F(0)
        g = self.pair
        return (g[a][b]*g[c][d] + g[a][c]*g[b][d] + g[a][d]*g[b][c]
                - self.mom[marks(a, b, c, d)]) / 2


def currents(params):
    # Sum the infinitely many current counts in three bins.  Scaling by
    # 2pq gives 2pq, (p-q)^2, p^2-q^2 for 0, positive even and odd.
    out = defaultdict(Counter)
    bins = [(2*p*q, (p-q)**2, p*p-q*q) for p, q in params]
    for state in product(range(3), repeat=len(EDGES)):
        w = prod(bins[i][j] for i, j in enumerate(state))
        if w == 0:
            continue
        boundary = occupied = 0
        for e, count in enumerate(state):
            if count:
                occupied |= bit(e)
            if count == 2:
                boundary ^= ENDS[e]
        out[boundary][occupied] += w
    return out


@lru_cache(None)
def component(edges, root):
    reached = bit(root)
    while True:
        old = reached
        for i, e in enumerate(ENDS):
            if edges & bit(i) and reached & e:
                reached |= e
        if reached == old:
            return reached


def joined(left, right):
    weights = Counter()
    for i, a in left.items():
        for j, b in right.items():
            weights[i | j] += a*b
    return weights


def clusters(edges, root):
    result = Counter()
    for e, count in edges.items():
        result[component(e, root)] += count
    return result


def mass(weights, target):
    return sum(n for c, n in weights.items() if c & target)


graphs = {mask: Spins(mask) for mask in subsets(ALL)}
D = graphs[ALL]
G = D.pair
cur = currents(PARAMS)
vac = cur[0]
Z = sum(vac.values())
assert Z * 2**len(V) == D.Z * 2**len(EDGES)
for b in range(ALL+1):
    assert F(sum(cur[b].values()), Z) == D.mom[b]
print("Spin and current sums agree for all 64 boundaries.")
row = {(a, b): clusters(joined(cur[marks(a, b)], vac), a)
       for a, b in product(V, repeat=2)}


def outside(c):
    return graphs[ALL ^ c]


@lru_cache(None)
def meeting(x, y, root):
    return clusters(joined(cur[x], cur[y]), root)


def loss(c, i, j):
    return G[i][j] - outside(c).pair[i][j]


for a, b, i in product(V, repeat=3):
    assert F(mass(row[a, b], bit(i)), Z**2) == G[a][i]*G[i][b]
    assert sum(n*loss(c, a, b) for c, n in row[i, i].items()) / Z**2 == G[a][i]*G[i][b]
for a, b, i, l in product(V, repeat=4):
    h = row[a, b]
    j = D.J(a, b, i, l)
    assert F(mass(meeting(marks(a, b), marks(i, l), a), bit(i)), Z**2) == j
    assert sum(n*loss(c, i, l) for c, n in h.items()) / Z**2 == j
    two = F(sum(n for c, n in h.items() if c & bit(i) and c & bit(l)), Z**2)
    sq = sum(n*loss(c, i, l)**2 for c, n in h.items()) / Z**2
    assert two + sq == G[i][l]*(G[a][i]*G[b][l] + G[a][l]*G[b][i])
    erased = sum(n*loss(c, i, a)*loss(c, i, b) for c, n in row[l, l].items()) / Z**2
    assert erased == sq <= G[i][l]*j
weights = [1, 3, 0, 2, 5, 4]
for l in V:
    squared = sum(n*sum(weights[i]*weights[j]*loss(c, i, j) for i, j in product(V, repeat=2))**2
                  for c, n in row[l, l].items()) / Z**2
    row_sum = sum(G[l][i]*weights[i] for i in V)
    fourth = sum(D.J(l, i, j, k)*weights[i]*weights[j]*weights[k]
                 for i, j, k in product(V, repeat=3))
    assert squared <= row_sum * fourth
print("(7)-(9) pass for all 1,296 ordered quadruples, including repeated marks.")

# Evaluate the replica identity by direct external-field spin sums.
for a, b in product(V, repeat=2):
    left = D.field[0]*D.field[marks(a, b)] - D.field[bit(a)]*D.field[bit(b)]
    right = sum(n*outside(c).field[0]**2 for c, n in row[a, b].items()) / Z**2
    assert left == right
print("(14) passes for 36 marked pairs with a nonconstant test field.")


def derivative(e, *sites):
    b = marks(*sites)
    return D.mom[b ^ e] - D.mom[b]*D.mom[e]


cases = 0
for (x, y), e in zip(EDGES, ENDS):
    for a, b, c, d in combinations_with_replacement(V, 4):
        cycles = ((b, c, d), (c, d, b), (d, b, c))
        lhs = (sum(derivative(e, a, i)*G[j][k] + G[a][i]*derivative(e, j, k)
                   for i, j, k in cycles) - derivative(e, a, b, c, d)) / 2
        rhs = F(0)
        for u, v in ((x, y), (y, x)):
            for comp, n in row[u, a].items():
                H = outside(comp)
                rhs += n*(H.J(v, b, c, d) + sum(
                    H.pair[v][i]*loss(comp, j, k) for i, j, k in cycles))
        assert lhs == rhs / Z**2 and lhs >= 0
        cases += 1
print(f"(15) passes for {cases} edge derivatives with all unordered mark lists.")


def form(g, f):
    return sum(f[i]*g[i][j]*f[j] for i, j in product(V, repeat=2))


def solve(g, target, support):
    indices = [i for i in V if bit(i) & support]
    rows = [[g[i][j] for j in indices]+[target[i]] for i in indices]
    for k in range(len(rows)):
        pivot = rows[k][k]
        assert pivot > 0
        rows[k] = [x/pivot for x in rows[k]]
        for i in range(len(rows)):
            if i != k:
                rows[i] = [x-rows[i][k]*y for x, y in zip(rows[i], rows[k])]
    return {i: row[-1] for i, row in zip(indices, rows)}


tests = [tuple(int(j == i) for j in V) for i in V] + [(1, 2, 3, 4, 5, 6), (1, 0, 0, 0, 2, 0)]
strict = 0
for f in tests:
    q = [sum(G[i][j]*f[j] for j in V) for i in V]
    # On each active face the optimum is the unconstrained projection
    # there or lies on a smaller face, which is also enumerated.
    feasible = {}
    for s in subsets(ALL):
        coeff = solve(G, q, s)
        if all(t >= 0 for t in coeff.values()):
            feasible[s] = sum(q[i]*t for i, t in coeff.items())
    pred = {s: max(feasible[t] for t in subsets(s) if t in feasible) for s in subsets(ALL)}
    for s in subsets(ALL):
        delta = form(G, f) - form(outside(s).pair, f)
        assert 0 <= delta <= pred[s]
        if delta < pred[s]:
            strict += 1
        for t in subsets(s):
            assert pred[s] <= pred[t] + pred[s ^ t]
print(f"(3) passes for {len(tests)*(ALL+1)} test/set pairs ({strict} strict upper bounds) and all bipartitions.")

for t in subsets(ALL):
    # A vacuum on D-T is the full vacuum conditioned to avoid all edges incident to T.
    allowed = sum(bit(i) for i, edge in enumerate(ENDS) if not edge & t)
    sub = {e: n for e, n in vac.items() if e & allowed == e}
    mixed = joined(sub, vac)
    for v in V:
        if t & bit(v):
            continue
        m11 = 1 - F(mass(row[v, v], t), Z**2)
        m10 = 1 - F(mass(clusters(mixed, v), t), sum(sub.values())*Z)
        assert m11 <= m10 and m10**2 <= m11
print("(10) passes for every deleted set and surviving starting vertex.")

f = tuple(F(i+1, 21) for i in V)
h = form(G, f)
j = sum(f[a]*f[b]*f[c]*f[d]*D.J(a, b, c, d) for a, b, c, d in product(V, repeat=4))
law = defaultdict(F)
for x, y in product(V, repeat=2):
    for c, n in clusters(cur[marks(x, y)], x).items():
        law[c] += f[x]*f[y]*n / (Z*h)
assert sum(law.values()) == 1
expected_loss = sum(p*(h-form(outside(c).pair, f)) for c, p in law.items())
assert expected_loss >= 2*j/(3*h)
for v in V:
    visits = sum(p * mass(row[v, v], c) for c, p in law.items()) / Z**2
    assert visits <= 2*sum(G[v][i]*f[i] for i in V)**2 / h
print("(12) passes for a nonuniform source distribution and all six starting vertices.")

# Plane = {2,3}.  On the far side the ladder's couplings dominate the
# mirror image.  Leave them in place to test the effect of extra edges.
plane = bit(2) | bit(3)
near = currents(PARAMS[:3] + ((1, 1),)*4)[0]
mixed = joined(near, vac)
for u in (0, 1):
    full_hit = F(mass(row[u, u], plane), Z**2)
    mix_hit = F(mass(clusters(mixed, u), plane), Z*sum(near.values()))
    assert full_hit <= 2*mix_hit and mix_hit <= G[u][u+4]
print("(16) passes both half-space comparisons for each of two reflected pairs.")
