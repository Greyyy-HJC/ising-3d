"""Lower bound on the dropped positive expectation in Huebner #398130."""

from fractions import Fraction as F
from pathlib import Path
from itertools import product
from math import prod
import ast, base64, lzma, json
import numpy as np
from hashlib import sha256
import subprocess, tempfile

if not __debug__:
    raise RuntimeError("Assertions required")

P, U, M = 1703502150000, 1 << 40, 11039829634
H = F(80836201128337, 25000000)
B = 19000000
ROOT = Path(__file__).resolve().parent


def even_rows():
    t = ast.parse((ROOT / "huebner21-7/run.py").read_text())
    node = next(
        x
        for x in t.body
        if isinstance(x, ast.Assign) and getattr(x.targets[0], "id", None) == "WITNESS"
    )
    witness = json.loads(
        lzma.decompress(base64.b85decode("".join(ast.literal_eval(node.value).split())))
    )
    assert witness[:2] == [P, M]
    assert len(witness[4]) == 27
    assert all(U < graph[6] == 1703498350000 < P for graph in witness[4])
    nodes = [
        x
        for x in t.body
        if isinstance(x, ast.Assign) and getattr(x.targets[0], "id", None) == "AUX"
    ]
    s = ast.literal_eval(nodes[0].value.args[0].args[0])
    b, rows = json.loads(lzma.decompress(base64.b85decode("".join(s.split()))))[-1]
    assert b == B
    return [(i, w) for i, j, w in rows if j == 0]


def norm(x):
    return sum(map(abs, x))


def adj(x, y):
    return sum(abs(a - b) for a, b in zip(x, y)) == 1


def layer(j):
    return [x for x in product(range(-j, j + 1), repeat=3) if norm(x) == j]


C = layer(0) + layer(1)
S = layer(2)
A = layer(3)


def annulus():
    rows = even_rows()
    assert all(0 < i < 2**18 and i.bit_count() % 2 == 0 and w >= 0 for i, w in rows)
    vals = np.zeros(1 << 18, dtype=object)
    for i, w in rows:
        vals[i] += w
    for k in range(18):
        x = vals.reshape(-1, 2, 1 << k)
        d = x[:, 0] - x[:, 1]
        x[:, 0] += x[:, 1]
        x[:, 1] = d
    ix = np.arange(1 << 18, dtype=np.int32)
    n2, n3 = np.zeros((2, len(ix)), dtype=np.int32)
    counts = [0] * 4
    for x in A:
        mask = sum(1 << i for i, y in enumerate(S) if adj(x, y))
        d = mask.bit_count()
        counts[d] += 1
        if d == 1:
            continue
        k = np.bitwise_count(ix & mask)
        (n2 if d == 2 else n3)[:] += (0 < k) & (k < d)
    assert counts == [0, 6, 24, 8]
    num = den = 0
    for j in range(25):
        for k in range(9):
            part = vals[(n2 == j) & (n3 == k)]
            w = (
                (P**2 + U**2) ** (24 - j)
                * (2 * P * U) ** j
                * (P**3 + U**3) ** (8 - k)
                * (P * P * U + P * U * U) ** k
            )
            num += w * sum(part)
            den += w * len(part)
    return F(num, M * den)


def zmax():
    edges = [(i, j) for i, x in enumerate(C) for j, y in enumerate(C[:i]) if adj(x, y)]
    hood = [[i for i, y in enumerate(C) if adj(x, y)] for x in S]
    deg = [6 - len(h) for h in hood]
    assert len(edges) == 6 and sum(deg) == 78 and sum(map(len, hood)) == 30
    num = 0
    for c in product([0, 1], repeat=7):
        k = sum(c[i] == c[j] for i, j in edges)
        a = P**k * U ** (6 - k)
        for h, d in zip(hood, deg):
            n = len(h)
            m = sum(c[i] for i in h)
            a *= P**d * P ** (n - m) * U**m + U**d * P**m * U ** (n - m)
        num += a
    return F(num, 128 * (P * U) ** 18 * prod(P**d + U**d for d in deg))


def zlayer4():
    # Pinned + spins on layer 4. The shell law is not invariant under a global flip.
    words = np.arange(1 << 18, dtype=np.uint32).reshape((2,) * 18)
    best = words.copy()
    from itertools import permutations

    for perm in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            order = [S.index(tuple(x[a] * b for a, b in zip(perm, signs))) for x in S]
            axes = tuple(17 - i for i in reversed(order))
            np.minimum(best, words.transpose(axes), out=best)
    states, sizes = np.unique(best, return_counts=True)
    assert len(states) == 6456 and sum(map(int, sizes)) == 1 << 18
    sizes = sizes.astype(object)
    for v in A:
        mask = sum(1 << i for i, y in enumerate(S) if adj(v, y))
        d = mask.bit_count()
        table = np.array(
            [P ** (6 - k) * U**k + P**k * U ** (6 - k) for k in range(d + 1)],
            dtype=object,
        )
        sizes *= table[np.bitwise_count(states & mask)]
    center = np.zeros(len(states), dtype=object)
    for central in (0, 1):
        arm = np.ones(len(states), dtype=object)
        for v in C[1:]:
            mask = sum(1 << i for i, y in enumerate(S) if adj(v, y))
            assert mask.bit_count() == 5
            table = np.array(
                [P ** (6 - k) * U**k + P**k * U ** (6 - k) for k in range(7)],
                dtype=object,
            )
            arm *= table[np.bitwise_count(states & mask) + central]
        center += arm
    return F(sum(sizes * center), 128 * (P * U) ** 18 * sum(sizes))


def transfer():
    with tempfile.TemporaryDirectory(dir=ROOT) as d:
        exe = Path(d) / "layers"
        subprocess.run(
            ["g++", "-std=c++17", "-O3", str(ROOT / "layers.cpp"), "-o", str(exe)],
            check=True,
        )
        outputs = subprocess.check_output([str(exe)], text=True)
    assert outputs == (ROOT / "layers.txt").read_text()
    results = []
    for line in outputs.splitlines():
        n, e, h, l, m, r, s = map(int, line.split())
        assert 0 < l <= r and 0 < s <= m
        results.append((n, e, h, F(l - m, l + m), F(r - s, r + s)))
    assert [x[:3] for x in results] == [(1, 0, 2), (2, 1, 2), (5, 4, 4), (21, 32, 12)]
    t = F(P - U, P + U)
    assert results[0][3] <= t <= results[0][4]
    assert results[1][3] <= (t + t**3) / (1 + t**4) <= results[1][4]
    # Independent exact check on the four-layer cross using integer matrix products.
    W = [P ** (4 - i) * U**i for i in range(5)]
    D = [W[sum(((u >> k) ^ (u >> 2)) & 1 for k in (0, 1, 3, 4))] for u in range(32)]
    T = [
        [P ** (5 - (u ^ v).bit_count()) * U ** ((u ^ v).bit_count()) for v in range(32)]
        for u in range(32)
    ]
    f = [D[u] * sum(T[u][v] * D[v] for v in range(32)) for u in range(32)]
    z = [
        sum(
            f[u] * T[u][v] * f[v]
            for u in range(32)
            for v in range(32)
            if (u ^ v) & 4 == r
        )
        for r in [0, 4]
    ]
    assert results[2][3] <= F(z[0] - z[1], z[0] + z[1]) <= results[2][4]
    return results[3][3:]


def show(x, digits):
    n = int(x * 10**digits)
    return str(n // 10**digits) + "." + str(n % 10**digits).zfill(digits)


if __name__ == "__main__":
    digests = {
        7: "5f2187763323db1d1444d68503e377a81667c3cdfe32c2051e03ae7ab6839c21",
        8: "f7b084af2dd172744ba6a4ca9e1da32f982e4eb3aff4f0c61a4b86b3f32ae380",
    }
    for i in (7, 8):
        assert (
            sha256((ROOT / f"huebner21-{i}/run.py").read_bytes()).hexdigest()
            == digests[i]
        )
    l = annulus()
    z = zlayer4()
    assert z < zmax()
    assert len(even_rows()) == 281 and l > 379825 and 0 < z < F("8.078311083782")
    assert l / z > F("47017.87591948")
    h = H - l / z
    lower_g, upper_g = transfer()
    g = F("0.2939562590072")
    assert g < lower_g < upper_g < F("0.2939562590080")
    assert B - 2 * h - 2 * B * g - B * g * g < 0
    c = (h + B * g) * (1 - g) / (1 + g)
    assert 1 < c < F("4795542.499")
    t = F(P - U, P + U)
    estimate = sum(t**j / j for j in range(1, 32, 2)) + 1 / (6 * c) + 1 / (36 * c * c)
    lo = F("0.2189100917004669")
    hi = F("0.22400772")
    old = F("0.2189100915113876")
    assert old < lo < estimate < hi
    print(
        "The following inference uses both upstream results, including the lower binary64 assumptions."
    )
    print("annulus L >", show(l, 8))
    print("Z ceiling < 8.078311083782")
    print("reduction in H >", show(l / z, 8))
    print("g >", show(g, 13))
    print("rational estimate >", show(estimate, 19))
    print("interval", show(lo, 16), "< beta_c <", show(hi, 8))
    print("width", show(hi - lo, 16))
    print("gain vs #398130", show(lo - old, 16))
