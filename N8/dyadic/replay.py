# SPDX-License-Identifier: Apache-2.0
"""Replay Hübner #398130 with integer dyadics on all 27 signed graphs.

Adapted from the #10616 checker by Xiao Huang and the #5924 dyadic
implementation by Jacob Damböck. See README.md for credit and proof.
"""
import ast
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

if not __debug__:
    raise SystemExit("Enable assertions for verification.")
for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np

N8 = Path(__file__).resolve().parents[1]
OLD = N8 / "alternative/upstream"
CPP = OLD / "dyadic.cpp"


def verified(path, digest):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == digest, path
    return raw.decode("utf8")


def runner():
    # Only extract the two self-contained functions, avoiding unused Arb imports.
    src = verified(OLD / "verify.py", "558ff452013e8d5838ae44266eefd706b2604094622f264dd2565d5b770b5c8b")
    mod = ast.parse(src)
    mod.body = [f for f in mod.body if isinstance(f, ast.FunctionDef)
                and f.name in ("require", "replay_graph_dyadic")]
    assert len(mod.body) == 2
    scope = {"np": np, "subprocess": subprocess}
    exec(compile(mod, str(OLD / "verify.py"), "exec"), scope)
    return scope["replay_graph_dyadic"]


def adapted_source():
    src = verified(N8 / "huebner21-7/run.py", "5f2187763323db1d1444d68503e377a81667c3cdfe32c2051e03ae7ab6839c21")

    def splice(start, end, body):
        nonlocal src
        i = src.index(start)
        j = src.index(end, i)
        src = src[:i] + body + src[j:]

    def replace(old, new):
        nonlocal src
        assert src.count(old) == 1, old
        src = src.replace(old, new)

    # Run one signed graph per call. Leaf order is the retained bond order.
    splice("        init = 1 if i < 1499", "        ps.append(mask)",
           "        assert len(signs) == 1\n"
           "        op.append((A, mask, (), (signs[0] >> i) & 1))\n")
    # Keep the checked contraction plan. No floating point tensor is evaluated.
    splice("    # For each subproduct, identify", "def marginals(",
           """    assert N > m and len(signs) == 1
    cost = [0] * (N-m)
    for axes, mask, children, _ in op:
        if children:
            for j in bits(mask):
                cost[j] += 1 << len(axes)
    pins = sorted(range(N-m), key=cost.__getitem__)
    varying = ((1 << (N-m)) - 1) ^ (1 << pins[-1])
    more = {j for _, mask, children, _ in op for j in children
            if (mask ^ op[j][1]) & varying}
    return [solve(op, more, n, m, pins, int(R*UNIT))]


""")
    replace("ratio = R / UNIT", "ratio = Fraction(R, UNIT)")
    replace("np.full(1 << len(marks), np.nan)", "np.zeros(1 << len(marks), dtype=object)")
    replace("np.isfinite(weights).all() and (weights > 0).all()", "(weights > 0).all()")
    replace("math.floor(SCALE * (float(w) / float(weights[0])))",
            "(SCALE * int(w)) // int(weights[0])")
    splice("    assert sys.float_info.radix", "    delta = Q(3600", "")
    splice("    # Group only graphs", "    res = {a: SCALE",
           """    assert len(systems) == 27
    def work(entry):
        order, neg, keep, pin, perm, skip, R, tests = entry
        moment, = marginals(order, [neg], keep, pin, perm, skip, R)
        return moment
    for j, moment in enumerate(pool.map(work, systems)):
        order, neg, keep, pin, perm, skip, R, tests = systems[j]
        compare(moment, keep, tests, penalty)
        report("dyadic graph", j, "sites", len(order), "rows", len(tests), flush=True)
""")
    return src


def main():
    verified(CPP, "ffe0dcd38422faeeb6e0449a63d4fa1858f92ad62d260fa4e3e50fac5daaa8fd")
    replay = runner()
    src = adapted_source()
    with TemporaryDirectory() as temp:
        binary = Path(temp) / "dyadic"
        subprocess.run(["g++", "-O3", "-std=c++17", str(CPP), "-o", str(binary)], check=True)
        def solve(op, more, n, m, pins, ratio):
            assert sorted(pins) == list(range(len(pins)))
            assert (1 << 40) < ratio < (2 << 40)
            assert ratio**3 < 4 * (1 << 120)
            return replay(str(binary), op, more, n, m, pins, ratio)
        with ThreadPoolExecutor(max_workers=int(os.environ.get("N8_WORKERS", "4"))) as pool:
            env = {"solve": solve, "pool": pool, "__name__": "__main__"}
            exec(compile(src, "<dyadic lower replay>", "exec"), env)
            assert env["direct"] == "0.2189100568781247"
            assert env["ERROR"] == 2**21 and env["SCALE"] == 2**60


if __name__ == "__main__":
    main()
