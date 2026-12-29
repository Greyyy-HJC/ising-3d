"""Directed shell masses for N8 using a full fifth layer and a pinned sixth."""

import argparse
import ast
import base64
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations, product
import json
import lzma
from math import isqrt
from pathlib import Path
import subprocess
import tempfile

import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ROOT = Path(__file__).resolve().parent
P, U, M = 1703502150000, 1 << 40, 11039829634
H = F(80836201128337, 25000000)
B0 = 19000000
ORDER = [
    13,
    20,
    16,
    0,
    5,
    10,
    37,
    30,
    14,
    25,
    32,
    63,
    22,
    36,
    19,
    51,
    1,
    64,
    23,
    71,
    70,
    35,
    6,
    18,
    103,
    102,
    3,
    78,
    101,
    34,
    29,
    33,
    57,
    17,
    2,
    26,
    79,
    8,
    9,
    24,
    12,
    56,
    21,
    4,
    38,
    40,
    11,
    31,
    7,
    15,
    27,
    69,
    76,
    39,
    65,
    80,
    72,
    68,
    44,
    85,
    73,
    28,
    100,
    62,
    99,
    87,
    93,
    84,
    58,
    81,
    42,
    48,
    75,
    54,
    92,
    59,
    47,
    55,
    91,
    67,
    83,
    95,
    97,
    46,
    74,
    60,
    53,
    50,
    86,
    49,
    82,
    66,
    94,
    41,
    45,
    52,
    43,
    96,
    88,
    90,
    98,
    61,
    77,
    89,
]
ALT_ORDER = [
    29,
    5,
    12,
    35,
    21,
    20,
    101,
    34,
    28,
    17,
    4,
    63,
    71,
    8,
    70,
    103,
    18,
    16,
    78,
    2,
    25,
    23,
    33,
    62,
    51,
    85,
    11,
    31,
    3,
    1,
    37,
    84,
    36,
    15,
    26,
    100,
    27,
    19,
    13,
    14,
    30,
    68,
    56,
    69,
    73,
    99,
    64,
    38,
    24,
    79,
    0,
    42,
    10,
    102,
    72,
    40,
    6,
    93,
    65,
    39,
    87,
    7,
    9,
    58,
    57,
    44,
    80,
    48,
    22,
    46,
    59,
    81,
    54,
    47,
    86,
    92,
    91,
    76,
    55,
    75,
    97,
    32,
    83,
    67,
    53,
    95,
    50,
    74,
    98,
    89,
    45,
    94,
    77,
    66,
    90,
    96,
    41,
    43,
    82,
    60,
    52,
    61,
    49,
    88,
]


def ring(k):
    return [x for x in product(range(-k, k + 1), repeat=3) if sum(map(abs, x)) == k]


def adj(x, y):
    return sum(abs(a - b) for a, b in zip(x, y)) == 1


def mask(v, points):
    return sum(1 << i for i, w in enumerate(points) if adj(v, w))


S = ring(2)
Y = ring(3) + ring(4)
outer = ring(5)
assert (len(S), len(Y), len(outer)) == (18, 104, 102)


def orbits():
    words = np.arange(1 << 18, dtype=np.uint32).reshape((2,) * 18)
    best = words.copy()
    for perm in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            order = [S.index(tuple(x[a] * b for a, b in zip(perm, signs))) for x in S]
            axes = tuple(17 - i for i in reversed(order))
            np.minimum(best, words.transpose(axes), out=best)
    states, ix, sizes = np.unique(best.ravel(), return_inverse=True, return_counts=True)
    assert len(states) == 6456 and sum(map(int, sizes)) == 1 << 18
    return states, ix.ravel(), sizes.astype(object)


def read_masses(path, states):
    rows = [tuple(map(int, s.split())) for s in Path(path).read_text().splitlines()]
    assert [w for w, l, h, e in rows] == list(states)
    e_min = min(e for w, l, h, e in rows)
    assert all(0 < l <= h < (1 << 63) and 0 <= e - e_min < 128 for w, l, h, e in rows)
    lo = np.array([l << (e - e_min) for w, l, h, e in rows], dtype=object)
    hi = np.array([h << (e - e_min) for w, l, h, e in rows], dtype=object)
    return lo, hi


def build_input(mode, order):
    pins = [mask(v, S) for v in Y]
    stars = [mask(v, Y) for v in outer]
    edges = [
        (i, j) for i, x in enumerate(Y) for j, y in enumerate(Y) if i < j and adj(x, y)
    ]
    assert sum(v.bit_count() for v in pins) == 78
    assert len(edges) == 150
    assert sum(v.bit_count() for v in stars) == 246
    assert sorted(order) == list(range(104))
    assert mode in (0, 1)
    tables = [pins] + [(m % (1 << 64), m >> 64) for m in stars] + edges + [order]
    return "\n".join(" ".join(map(str, row)) for row in tables) + "\n"


def compute(exe, states, mode, order, workers):
    plan = build_input(mode, order)

    def part(ws):
        text = f"104 102 {len(ws)} {mode} 150\n" + plan + " ".join(map(str, ws)) + "\n"
        return subprocess.check_output([str(exe)], input=text, text=True)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        return "".join(pool.map(part, np.array_split(states, workers)))


def replay(states, workers, alternate):
    with tempfile.TemporaryDirectory(dir=ROOT) as work:
        exe = Path(work) / "contract"
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-Wall",
                "-Wextra",
                str(ROOT / "contract.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        for mode in (0, 1):
            result = compute(exe, states, mode, ORDER, workers)
            assert result == (ROOT / f"mass{mode}.txt").read_text()
            print("matched stored masses", mode, len(states), flush=True)
            if alternate:
                second = compute(exe, states, mode, ALT_ORDER, workers)
                read = lambda s: [
                    tuple(map(int, row.split())) for row in s.splitlines()
                ]
                for (v, a, b, e), (w, c, d, f) in zip(
                    read(result), read(second), strict=True
                ):
                    assert (
                        v == w
                        and e >= 0
                        and f >= 0
                        and (a << e) <= (d << f)
                        and (c << f) <= (b << e)
                    )
                print("second order overlaps", mode, len(states), flush=True)


def shell_rows(base):
    raw = (Path(base) / "huebner21-7/run.py").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "5f2187763323db1d1444d68503e377a81667c3cdfe32c2051e03ae7ab6839c21"
    )
    tree = ast.parse(raw)

    def decode(expr):
        s = ast.literal_eval(expr)
        return json.loads(lzma.decompress(base64.b85decode("".join(s.split()))))

    nodes = {
        x.targets[0].id: x.value
        for x in tree.body
        if isinstance(x, ast.Assign) and isinstance(x.targets[0], ast.Name)
    }
    assert decode(nodes["WITNESS"])[:2] == [P, M]
    b, rows = decode(nodes["AUX"].args[0].args[0])[-1]
    terms = [(i, w) for i, j, w in rows if j == 0]
    assert len(terms) == 281 and b == B0
    assert all(
        0 < i < (1 << 18) and i.bit_count() % 2 == 0 and w >= 0 for i, w in terms
    )
    return terms


def eval_q(ix, terms):
    # Use the sum over *all* words in each orbit. Q need not be invariant.
    vals = np.zeros(len(ix), dtype=object)
    for i, w in terms:
        vals[i] += w
    for k in range(18):
        x = vals.reshape(-1, 2, 1 << k)
        d = x[:, 0] - x[:, 1]
        x[:, 0] += x[:, 1]
        x[:, 1] = d
    sums = np.zeros(max(ix) + 1, dtype=object)
    np.add.at(sums, ix, vals)
    return sums


def eval_z(states):
    center = np.zeros(len(states), dtype=object)
    table = np.array(
        [P ** (6 - k) * U**k + P**k * U ** (6 - k) for k in range(7)], dtype=object
    )
    for central in (0, 1):
        arm = np.ones(len(states), dtype=object)
        for x in ring(1):
            m = mask(x, S)
            assert m.bit_count() == 5
            arm *= table[np.bitwise_count(states & m) + central]
        center += arm
    return center, 128 * (P * U) ** 18


def endpoints(states, ix, sz, terms):
    q = eval_q(ix, terms)
    z, scale = eval_z(states)
    lo, hi = read_masses(ROOT / "mass0.txt", states)
    lower = sum(np.minimum(q * lo, q * hi))
    upper = sum(np.maximum(q * lo, q * hi))
    assert lower > 0
    L = F(lower, M * sum(sz * hi))
    Lu = F(upper, M * sum(sz * lo))
    lo, hi = read_masses(ROOT / "mass1.txt", states)
    Z = F(sum(z * sz * hi), scale * sum(sz * lo))
    Zl = F(sum(z * sz * lo), scale * sum(sz * hi))
    assert F("1500780.08179891") < L <= Lu < F("1500780.08179893")
    assert F("5.37969810451147") < Zl <= Z < F("5.37969810451149")
    assert L / Z > F("278971.05983332")
    h = H - L / Z
    assert 0 < h < B0
    u = 10**12
    c = 3 * B0 - h - F(isqrt(int(8 * B0 * (B0 - h) * u * u)), u)
    assert c > 1 and (h + B0 + c) ** 2 <= 8 * B0 * c
    t = F(P - U, P + U)
    bound = sum(t**j / j for j in range(1, 32, 2)) + 1 / (6 * c) + 1 / (36 * c * c)
    assert bound > F("0.2189100926426981")
    print("L5 > 1500780.08179891")
    print("Z6 < 5.37969810451149")
    print("correction > 278971.05983332")
    print("conditional lower endpoint > 0.2189100926426981")
    return L, Lu, Zl, Z


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument(
        "--base", type=Path, default=ROOT.parent, help="original N8 directory"
    )
    p.add_argument("--workers", type=int, default=4)
    p.add_argument(
        "--alternate",
        action="store_true",
        help="repeat all masses in a second elimination order",
    )
    args = p.parse_args()
    states, ix, sz = orbits()
    replay(states, args.workers, args.alternate)
    endpoints(states, ix, sz, shell_rows(args.base))
