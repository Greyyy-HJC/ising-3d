#!/usr/bin/env python3
"""Standalone exact-arithmetic & python-flint Arb verifier for 3D Ising N8 (PC-90692).

Proves a strictly narrower rigorous two-sided interval [beta_lo, beta_hi] for the
zero-field, nearest-neighbor simple-cubic 3D Ising critical coupling beta_c
(each unordered bond counted once), strictly improving Physics Commons #5924
[0.2189014190022251, 0.22414706] (width 0.0052456409977749).

Components verified from scratch with zero floating-point assumptions:
  1) Lower odd certificate (D = 0):
     - Replays all 19 3D comparison graphs through integer rounded-down dyadic.cpp
       with exact tree/rounding-budget check (d <= 3600, error < 2^-39 < 2^21/2^60).
     - Certifies the exact C4 edge-disjoint 4-sector partition Q_NE, Q_NW, Q_SW, Q_SE
       of [-M_box, M_box]^2 \\ cross at coupling exp(2a) = P / 2^40 via 160-bit
       python-flint Arb (zero shared edges, exact binomial telescoping for r2_num).
     - Checks exact rational rho1 <= 2 t^2 / (1 + t^2), 115 odd congruences, 531 ordinary
       reflections (types 0,1,4), 2,350 path rows, 479 signed tests (R < P), and D = 0.
  2) Lower even susceptibility bound (chi(a) <= H + B g => beta_c > beta_lo):
     - Exact integer annulus-3 lower bound L = E_ann3[Q] over the 78 radius-3 bonds.
     - Exact upward-rounded corner propagation across all 2^18 shell corners: max V < 0.
     - Exact discriminant (H + B + C)^2 <= 8 B C and exact Fraction + Arb enclosure.
  3) Upper spectral-reflection certificate (beta_c < beta_hi):
     - Exact integer Bernstein positivity (polynomial + lower_table + splits) on both
       branches (a <= 2 and a >= 2), exact transverse symmetry and exact class sums.
     - Exact Fraction + Arb check 1 < r < exp(2 * beta_hi).
     - Exact integer Schur-complement PSD verification of all 32 Gram matrices, exact
       91 congruences, and all 3,236 shell orbit residuals strictly positive.

Usage:
  PYTHONDONTWRITEBYTECODE=1 python3 -B verify.py [--dyadic ./dyadic] [--workers 4] [--tamper]
"""
import argparse
import ast
import base64
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import gzip
import hashlib
import itertools
import json
import lzma
from math import factorial, isqrt, lcm
import math
from pathlib import Path
import subprocess
import sys

from flint import arb, ctx
import numpy as np

ROOT = Path(__file__).resolve().parent
LOWER_VENDOR = ROOT / "vendor" / "huebner_lower_run.py"
UPPER_VENDOR = ROOT / "vendor" / "huebner_upper_run.py"
LOWER_SHA256 = "32b2ae6c5dc4bfc6c460d88424672c111aa1a9960be0e4329fa79ffa953716f5"
UPPER_SHA256 = "80bc981349ff125fa083520ad4f072423865306626a828d44b5263252f926d33"

# Reference #5924 interval (exact display endpoints)
REF_5924_LO = Fraction("0.2189014190022251")
REF_5924_HI = Fraction("0.22414706")
REF_5924_WIDTH = REF_5924_HI - REF_5924_LO

U = 1 << 40
W_DEN = 1 << 36
Q0 = W_DEN ** 4  # Exactly 4 edge-disjoint C4 sector factors!
SCALE_ODD = 1 << 60
ERROR_ODD = 1 << 21
SCALE_EVEN = 1000
GRID_EVEN = 10 ** 6


def require(cond, msg):
    if not cond:
        raise ArithmeticError(msg)


def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_json_auto(path):
    p = Path(path)
    raw = p.read_bytes()
    if p.suffix == ".gz":
        raw = gzip.decompress(raw)
    return json.loads(raw.decode("utf-8"))


# ---------------------------------------------------------------------------
# Geometry (lower site ordering: radius then lexicographic, 25 sites)
# ---------------------------------------------------------------------------
def _norm(p):
    return sum(map(abs, p))


def _adj(p, q):
    return sum(abs(a - b) for a, b in zip(p, q)) == 1


def _bits(mask):
    while mask:
        k = mask & -mask
        yield k.bit_length() - 1
        mask ^= k


def _move(mask, perm):
    return sum(1 << perm[i] for i in _bits(mask))


SITES_LOW = sorted((p for p in itertools.product(range(-2, 3), repeat=3) if _norm(p) <= 2),
                   key=lambda p: (_norm(p), p))
SHELL_LOW = SITES_LOW[7:]
GROUP_LOW = []
for _ax in itertools.permutations(range(3)):
    for _sg in itertools.product((-1, 1), repeat=3):
        GROUP_LOW.append([SITES_LOW.index(tuple(p[k] * s for k, s in zip(_ax, _sg))) for p in SITES_LOW])


def equivalent_low(a, b):
    def shape(mask):
        pts = [SITES_LOW[i] for i in _bits(mask)]
        base = min(pts)
        return sorted(tuple(x - y for x, y in zip(p, base)) for p in pts)
    return any(shape(_move(a, perm)) == shape(b) for perm in GROUP_LOW)


def build_low_orbits():
    words = np.arange(1 << 18, dtype=np.uint32)
    best_oh = words.copy()
    for perm in GROUP_LOW:
        view = words.reshape((2,) * 18)
        axes = [24 - perm.index(i) for i in range(24, 6, -1)]
        img = view.transpose(axes).reshape(-1)
        np.minimum(best_oh, img, out=best_oh)
    best_flip = best_oh.copy()
    for perm in GROUP_LOW:
        view = words.reshape((2,) * 18)
        axes = [24 - perm.index(i) for i in range(24, 6, -1)]
        img = view.transpose(axes).reshape(-1)
        np.minimum(best_flip, img[::-1], out=best_flip)
    reps, index, sizes = np.unique(best_flip, return_inverse=True, return_counts=True)
    require(len(reps) == 3236 and int(sizes.sum()) == (1 << 18), "even shell orbit count")
    return best_oh, reps, index.reshape(-1), sizes


def load_huebner_lower_helpers(raw_bytes, expected_sha=LOWER_SHA256):
    require(hashlib.sha256(raw_bytes).hexdigest() == expected_sha, "lower vendor SHA-256")
    tree = ast.parse(raw_bytes.decode("utf-8"), filename="vendor/huebner_lower_run.py")
    body_keep = [n for n in tree.body if getattr(n, "lineno", 0) < 516]
    env = {"__name__": "pinned_huebner_lower_helpers"}
    exec(compile(ast.Module(body=body_keep, type_ignores=[]), "huebner_lower_helpers", "exec"), env)
    # Extract literal WITNESS without executing main body
    literals = [n.value for n in tree.body if isinstance(n, ast.Assign)
                and any(getattr(x, "id", None) == "WITNESS" for x in n.targets)]
    require(len(literals) == 1, "expected single WITNESS literal")
    encoded = "".join(ast.literal_eval(literals[0]).split())
    witness = json.loads(lzma.decompress(base64.b85decode(encoded)))
    return env, witness


def load_huebner_upper_ref(raw_bytes, expected_sha=UPPER_SHA256):
    require(hashlib.sha256(raw_bytes).hexdigest() == expected_sha, "upper vendor SHA-256")
    tree = ast.parse(raw_bytes.decode("utf-8"), filename="vendor/huebner_upper_run.py")
    [fn] = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "verify_upper"]
    require(ast.unparse(fn.body[-1]) == "return str(upper())", "unexpected upper entry point")
    fn.body[-1].value = ast.copy_location(ast.parse("locals()", mode="eval").body, fn.body[-1].value)
    env = {"__name__": "pinned_huebner_upper"}
    exec(compile(ast.fix_missing_locations(tree), "vendor/huebner_upper_run.py", "exec"), env)
    return env["verify_upper"]()


# ---------------------------------------------------------------------------
# 160-bit python-flint Arb certification of Q4 C4 edge-disjoint 2D partition
# ---------------------------------------------------------------------------
def build_q_ne_sector(M_box):
    verts = [(y, z) for y in range(0, M_box + 1) for z in range(0, M_box + 1)
             if (y, z) not in {(0, 0), (1, 0), (0, 1)}]
    vset = set(verts)
    edges = []
    for (y, z) in verts:
        for (ny, nz) in ((y + 1, z), (y, z + 1)):
            if (ny, nz) in vset:
                if y == 0 and ny == 0:
                    continue  # assigned to Q_NW so C4 rotations are strictly edge-disjoint
                edges.append(((y, z), (ny, nz)))
    def rot(p, k):
        y, z = p
        for _ in range(k):
            y, z = -z, y
        return (y, z)
    e_all = [{frozenset((rot(u, k), rot(v, k))) for u, v in edges} for k in range(4)]
    for i in range(4):
        for j in range(i + 1, 4):
            require(not (e_all[i] & e_all[j]), f"Q4 sector overlap {i},{j}")
    cross = {(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)}
    full_e = {frozenset(((y, z), (ny, nz)))
              for y in range(-M_box, M_box + 1) for z in range(-M_box, M_box + 1) if (y, z) not in cross
              for (ny, nz) in ((y + 1, z), (y, z + 1))
              if -M_box <= ny <= M_box and -M_box <= nz <= M_box and (ny, nz) not in cross}
    require(set().union(*e_all) == full_e, "Q4 sectors do not partition punctured square")
    return verts, edges


def build_q4_sectors_shell():
    def rot(p, k):
        y, z = p
        for _ in range(k):
            y, z = -z, y
        return (y, z)
    secs = []
    for k in range(4):
        b = rot((1, 1), k)
        a1 = rot((2, 0), k)
        a2 = rot((0, 2), k)
        secs.append((
            SHELL_LOW.index((0, b[0], b[1])),
            SHELL_LOW.index((0, a1[0], a1[1])),
            SHELL_LOW.index((0, a2[0], a2[1])),
        ))
    return secs


def expand_q4_factor_int(mask, u_n, l_n, r2_n, secs, orient):
    c1, c2 = (u_n, l_n) if orient == "ccw" else (l_n, u_n)
    arr = {mask: 1}
    for b_i, a1_i, a2_i in secs:
        m_x = (1 << a1_i) | (1 << b_i)
        m_y = (1 << a2_i) | (1 << b_i)
        m_z = (1 << a1_i) | (1 << a2_i)
        nxt = {}
        for im, kv in arr.items():
            nxt[im] = nxt.get(im, 0) + kv * W_DEN
            nxt[im ^ m_x] = nxt.get(im ^ m_x, 0) - kv * c1
            nxt[im ^ m_y] = nxt.get(im ^ m_y, 0) - kv * c2
            nxt[im ^ m_z] = nxt.get(im ^ m_z, 0) + kv * r2_n
        arr = nxt
    return arr


def _arb_hi_int(x):
    n = int(math.ceil(float(x.mid()))) + 10
    while arb(n - 1) > x:
        n -= 1
    while not (arb(n) > x):
        n += 1
    return n


def _arb_lo_int(x):
    n = int(math.floor(float(x.mid()))) - 10
    while x > arb(n + 1):
        n += 1
    while not (x > arb(n)):
        n -= 1
    return n


def certify_q4_arb(M_box, P, U_den=U, prec_bits=160):
    ctx.prec = prec_bits
    pf = arb(P) / arb(U_den)
    verts, edges = build_q_ne_sector(M_box)
    ys = sorted(set(y for y, z in verts))
    eset = {tuple(sorted((u, v))) for u, v in edges}
    cols = {y: sorted(z for yy, z in verts if yy == y) for y in ys}
    pf_pows = [pf ** k for k in range(M_box + 2)]

    def sweep_Z(pins_list):
        arr = [arb(1)]
        sh_tot = 0
        prev_zs, prev_y = [], None
        for y in ys:
            zs = cols[y]
            n = len(zs)
            if prev_y is not None:
                common = [z for z in prev_zs if z in zs and tuple(sorted(((prev_y, z), (y, z)))) in eset]
                n_c = len(common)
                inter = [arb(0)] * (1 << n_c)
                p_pos = [prev_zs.index(z) for z in common]
                for st in range(1 << len(prev_zs)):
                    code = 0
                    for bi, pi in enumerate(p_pos):
                        if (st >> pi) & 1:
                            code |= 1 << bi
                    inter[code] += arr[st]
                for bi in range(n_c):
                    step = 1 << bi
                    block = step << 1
                    for base in range(0, 1 << n_c, block):
                        for off in range(step):
                            i0 = base + off
                            i1 = i0 + step
                            a, b = inter[i0], inter[i1]
                            inter[i0] = pf * a + b
                            inter[i1] = a + pf * b
                c_pos = [zs.index(z) for z in common]
                arr = [arb(0)] * (1 << n)
                for st in range(1 << n):
                    code = 0
                    for bi, ci in enumerate(c_pos):
                        if (st >> ci) & 1:
                            code |= 1 << bi
                    arr[st] = inter[code]
            else:
                arr = [arb(1)] * (1 << n)
            for st in range(1 << n):
                eq_cnt = 0
                for i in range(n - 1):
                    if tuple(sorted(((y, zs[i]), (y, zs[i + 1])))) in eset:
                        if ((st >> i) ^ (st >> (i + 1))) & 1 == 0:
                            eq_cnt += 1
                if eq_cnt:
                    arr[st] = arr[st] * pf_pows[eq_cnt]
            for (yy, z), val in pins_list:
                if yy == y:
                    ci = zs.index(z)
                    for st in range(1 << n):
                        if ((st >> ci) & 1) != val:
                            arr[st] = arb(0)
            mx = max(float(v.mid()) for v in arr)
            if mx > 1e10:
                sh = math.frexp(mx)[1]
                inv2 = arb(2) ** (-sh)
                arr = [v * inv2 for v in arr]
                sh_tot += sh
            prev_zs, prev_y = zs, y
        tot = arb(0)
        for v in arr:
            tot += v
        return tot, sh_tot

    def mu_ball(a, b):
        z0, s0 = sweep_Z([(a, 0), (b, 0)])
        z1, s1 = sweep_Z([(a, 0), (b, 1)])
        require(s0 == s1, "Q4 transfer scale mismatch")
        return (z0 - z1) / (z0 + z1)

    return {"u": mu_ball((2, 0), (1, 1)), "l": mu_ball((0, 2), (1, 1)), "r2": mu_ball((2, 0), (0, 2))}


# ---------------------------------------------------------------------------
# Integer dyadic contraction runner for the 19 3D comparison graphs
# ---------------------------------------------------------------------------
def replay_graph_dyadic(executable, op, more, n, m, pins, R_int):
    lines = [f"{R_int} {len(op)} {len(pins)}", " ".join(map(str, pins))]
    depth = 0
    uses = [0] * len(op)
    for i, (axes, mask, children, fn) in enumerate(op):
        require(len(set(axes)) == len(axes) <= 24, "axis count")
        require(mask < (1 << len(pins)), "pin mask")
        if not children:
            require(fn in (0, 1), "leaf sign")
            lines.append(f"{len(axes)} 0 -1 -1 {mask} {fn} 0")
            depth += 1
            continue
        require(1 <= len(children) <= 2, "child count")
        for ch in children:
            require(0 <= ch < i, "DAG order")
            uses[ch] += 1
        a, b = list(children) + [-1] * (2 - len(children))
        left = op[a][0]
        right = [] if b < 0 else op[b][0]
        require(mask == (op[a][1] | (0 if b < 0 else op[b][1])), "mask union")
        scope = set(left) | set(right)
        require(set(axes) <= scope, "output scope")
        summed = sorted(scope - set(axes))
        require(len(summed) <= 4, "sum count")
        depth += (1 << len(summed)) - 1
        lines.append(f"{len(axes)} {len(summed)} {a} {b} {mask} 0 {int(i in more)}")
        for bit in list(reversed(axes)) + summed:
            def stride(labels):
                return 0 if bit not in labels else 1 << (len(labels) - 1 - labels.index(bit))
            lines.append(f"{stride(left)} {stride(right)}")
    require(uses == [1] * (len(op) - 1) + [0] and depth <= 3600, "tree / rounding budget")
    root = op[-1][0]
    require(sorted(root) == list(range(n, m)), "root axes")
    res = subprocess.run([executable], input="\n".join(lines) + "\n",
                         capture_output=True, check=True, text=True)
    words = np.empty((1 << len(pins), 1 << len(root)), dtype=object)
    indices = [root.index(k) for k in range(n, m)]
    seen = set()
    for line in res.stdout.splitlines():
        b_val, *row = map(int, line.split())
        require(len(row) == (1 << len(root)) and 0 <= b_val < len(words) and b_val not in seen, "dyadic output")
        seen.update((b_val, len(words) - 1 - b_val))
        exact = [((w % (1 << 52)) + (1 << 52)) << (w >> 52) for w in row]
        words[b_val] = np.array(exact, dtype=object).reshape((2,) * len(root)).transpose(indices).reshape(-1)
        words[-1 - b_val] = words[b_val, ::-1]
    require(len(seen) == len(words), "incomplete dyadic output")
    return words


def compute_all_graph_moments(lower_raw_bytes, dyadic_exe, workers):
    """Replay all 19 comparison graphs through dyadic.cpp and return exact signed-test vectors."""
    require(hashlib.sha256(lower_raw_bytes).hexdigest() == LOWER_SHA256, "lower vendor SHA-256")
    src = lower_raw_bytes.decode("utf-8")

    def splice(a, b, text):
        nonlocal src
        i = src.index(a)
        j = src.index(b, i)
        src = src[:i] + text + src[j:]

    splice("        init = 1 if i < 1499", "        ps.append(mask)",
           "        op.append((A, mask, (), s))\n")
    splice("    seq = [(i, z, f, i not in more)", "def marginal(",
           "    return solve(op, more, n, m, pins, int(R*UNIT))\n\n")
    splice("    weights = np.empty(", "    # Cache only", "")
    splice("    assert sys.float_info.radix", "    U = UNIT", "")
    src = src.replace("float(H)", "str(H)").replace("float(c)", "str(c)")
    src = src.replace("ratio = R / UNIT", "ratio = Fraction(R, UNIT)")
    src = src.replace("np.full(1 << len(marks), np.nan)", "np.zeros(1 << len(marks), dtype=object)")
    src = src.replace("np.isfinite(weights).all() and (weights > 0).all()", "(weights > 0).all()")
    src = src.replace("math.floor(SCALE * (float(w) / float(weights[0])))",
                      "(SCALE * int(w)) // int(weights[0])")
    # Capture per-test vectors instead of just verifying old witness!
    old_loop = "    for j, (order, neg, keep, pin, perm, skip, R, tests) in enumerate(systems):"
    i0 = src.index(old_loop)
    j0 = src.index("        compare(moment,", i0)
    src = src[:i0] + (
        "    def work(entry):\n"
        "        order, neg, keep, pin, perm, skip, R, tests = entry\n"
        "        return marginal(order, neg, keep, pin, perm, skip, R)\n"
        "    for j, moment in enumerate(pool.map(work, systems)):\n"
        "        order, neg, keep, pin, perm, skip, R, tests = systems[j]\n"
        "        _RAW_MOMENTS.append((j, R, keep, tests, dict(moment)))\n"
    ) + src[j0:]
    # Stop cleanly right after verify_lower returns (skip old even check!)
    src = src.replace("direct = verify_lower([P, M, equations, folds, graphs], out)",
                      "direct = verify_lower([P, M, equations, folds, graphs], out)\n_OUT_HASH[0] = direct\nraise SystemExit(0)")

    def _solve(op, more, n, m, pins, R_int):
        return replay_graph_dyadic(str(dyadic_exe), op, more, n, m, pins, R_int)

    raw_moments = []
    out_hash = [None]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        try:
            exec(compile(src, "<pinned lower with dyadic>", "exec"),
                 {"solve": _solve, "pool": pool, "__name__": "__main__",
                  "_RAW_MOMENTS": raw_moments, "_OUT_HASH": out_hash})
        except SystemExit:
            pass
    require(len(raw_moments) == 19, f"expected 19 graphs, got {len(raw_moments)}")
    return raw_moments


# ---------------------------------------------------------------------------
# Verification routines
# ---------------------------------------------------------------------------
def verify_lower_odd(env, witness, odd_cert, raw_moments, orbit_oh, arb_balls_override=None):
    P0, M0, equations, folds, _, paths, _, _ = witness
    require(odd_cert.get("scheme") == "Q4_edge_disjoint_C4", "unexpected odd cert scheme")
    P = int(odd_cert["P"])
    M = int(odd_cert["M"])
    M_box = int(odd_cert["M_box"])
    u_num = int(odd_cert["u_num"])
    l_num = int(odd_cert["l_num"])
    r2_num = int(odd_cert["r2_num"])
    rho1_num = int(odd_cert["rho1_num"])
    eq_w = odd_cert["eq_w"]
    fold_w = odd_cert["fold_w"]
    path_ccw_w = odd_cert["path_ccw_w"]
    path_cw_w = odd_cert["path_cw_w"]
    path_diag_w = odd_cert["path_diag_w"]
    graph_w = odd_cert["graph_w"]

    require(M > 0 and U < P < 2 * U and M_box >= 3, "P, M, or M_box range")
    require(int(odd_cert["W_DEN"]) == W_DEN, "W_DEN mismatch")
    require(len(eq_w) == len(equations) == 115, "eq_w count")
    require(len(fold_w) == len(folds) == 531, "fold_w count")
    require(len(path_ccw_w) == len(path_cw_w) == len(path_diag_w) == len(paths) == 2350, "path_w count")
    require(len(graph_w) == 479, "graph_w count")
    require(all(type(x) is int for x in eq_w + fold_w + path_ccw_w + path_cw_w + path_diag_w + graph_w), "integer weights")
    require(all(x >= 0 for x in fold_w + path_ccw_w + path_cw_w + path_diag_w + graph_w), "negative inequality weight")

    # Dyadic rounding budget theorem: delta = 3600 / 2^52, 2*delta/(1-delta) + 2^-60 < 2^-39 < 2^21/2^60
    delta_dy = Fraction(3600, 1 << 52)
    require(2 * delta_dy / (1 - delta_dy) + Fraction(1, SCALE_ODD) < Fraction(1, 1 << 39) <= Fraction(ERROR_ODD, SCALE_ODD),
            "dyadic error budget")

    # Certify exact C4 edge-disjoint 4-sector partition via 160-bit Arb!
    balls = certify_q4_arb(M_box, P) if arb_balls_override is None else arb_balls_override
    ctx.prec = 160
    require(0 < u_num and (balls["u"] * arb(W_DEN) > arb(u_num)), "u_num exceeds certified Arb Q4 lower bound")
    require(0 < l_num and (balls["l"] * arb(W_DEN) > arb(l_num)), "l_num exceeds certified Arb Q4 lower bound")
    require(0 < r2_num and (arb(r2_num) > balls["r2"] * arb(W_DEN)), "r2_num below certified Arb Q4 upper bound")

    # Certify exact rational rho1 <= 2 t^2 / (1 + t^2)
    t_rat = Fraction(P - U, P + U)
    rho1_exact = 2 * t_rat * t_rat / (1 + t_rat * t_rat)
    require(0 < rho1_num and Fraction(rho1_num, W_DEN) <= rho1_exact, "rho1 exceeds exact 2t^2/(1+t^2)")

    # Check odd congruences (exact congruence + odd parity)
    terms = [(1, -M)]
    for (a, b, _), wi in zip(equations, eq_w, strict=True):
        require(0 < a < (1 << 25) and 0 < b < (1 << 25) and a.bit_count() % 2 == 1 and equivalent_low(a, b),
                "odd congruence check")
        if wi:
            terms.extend([(b, wi), (a, -wi)])

    new_folds = [(e, a, s, wi) for (e, a, s, _), wi in zip(folds, fold_w, strict=True) if wi > 0]
    extra, shell_pen = env["expand"](new_folds)
    poly, _ = env["local"](P, terms + extra, 1)
    den = 128 * (1 << 18) * (P * U) ** 18
    penalty = {a: 0 for a in poly if a.bit_count() % 2}
    require(len(penalty) == 3220, "odd orbit count")
    for a, wi in shell_pen.items():
        penalty[a] += SCALE_ODD * wi

    # Mirror geometries for m=0 (x=0) and m=1 (x=y)
    geom_m = []
    for m in (0, 1):
        sgn = lambda x, mm=m: x[0] - mm * x[1]
        mir = lambda x, mm=m: (x[1], x[0], x[2]) if mm else (-x[0], x[1], x[2])
        reps_g = [j for j, x in enumerate(SHELL_LOW) if sgn(x) > 0]
        mates_g = [SHELL_LOW.index(mir(SHELL_LOW[j])) for j in reps_g]
        bridges = []
        for z in itertools.product(range(-3, 4), repeat=3):
            if _norm(z) != 3 or sgn(z) != 0:
                continue
            adj = [j for j, x in enumerate(SHELL_LOW) if _adj(x, z) and sgn(x) >= 0]
            if len(adj) == 2:
                flag = sum(1 << reps_g.index(j) for j in adj if j in reps_g)
                bridges.append((sum(1 << j for j in adj), flag))
        geom_m.append((reps_g, mates_g, bridges))

    # Exact integer Q4 expansion (m=0, Q0 = W_DEN^4) and diagonal expansion (m=1, <= 4 bridges)
    secs = build_q4_sectors_shell()
    path_out = Counter()
    for idx, (m, mask, h, _) in enumerate(paths):
        reps_g, mates_g, bridges = geom_m[m]
        require(m in (0, 1) and 0 < mask < (1 << 18) and mask.bit_count() % 2 == 1, "path mask")
        require(all(not ((mask >> i) & 1) for i in mates_g) and 0 <= h < (1 << len(reps_g)), "path sign")
        if m == 0:
            require(all(flag == 0 for _, flag in bridges), "m=0 fixed-plane bridges")
            for orient, wi in (("ccw", path_ccw_w[idx]), ("cw", path_cw_w[idx])):
                if wi == 0:
                    continue
                arr = expand_q4_factor_int(mask, u_num, l_num, r2_num, secs, orient)
                arr = {im: kv * wi for im, kv in arr.items()}
                for j, (u, mt) in enumerate(zip(reps_g, mates_g)):
                    a0 = (1 << u) | (1 << mt)
                    sgn_v = -1 if ((h >> j) & 1) else 1
                    delta = {im ^ a0: kv * sgn_v for im, kv in arr.items()}
                    for im, kv in delta.items():
                        arr[im] = arr.get(im, 0) + kv
                for im, kv in arr.items():
                    path_out[int(orbit_oh[im])] += kv
        else:
            wi = path_diag_w[idx]
            require(path_ccw_w[idx] == 0 and path_cw_w[idx] == 0, "nonzero Q4 weight on m=1 row")
            if wi == 0:
                continue
            arr = {mask: wi * Q0}
            for bmask, flag in bridges:
                if h & flag:
                    continue
                add = Counter()
                for im, kv in arr.items():
                    require(kv % W_DEN == 0, "path divisibility")
                    add[im ^ bmask] -= rho1_num * (kv // W_DEN)
                for im, kv in add.items():
                    arr[im] = arr.get(im, 0) + kv
            for j, (u, mt) in enumerate(zip(reps_g, mates_g)):
                a0 = (1 << u) | (1 << mt)
                sgn_v = -1 if ((h >> j) & 1) else 1
                delta = {im ^ a0: kv * sgn_v for im, kv in arr.items()}
                for im, kv in delta.items():
                    arr[im] = arr.get(im, 0) + kv
            for im, kv in arr.items():
                path_out[int(orbit_oh[im])] += kv
    for im, kv in path_out.items():
        penalty[im] += -((-kv * SCALE_ODD) // Q0)

    # Exact integer 3D comparison graph tests (every graph must satisfy R < P!)
    compare = env["accelerate"]()
    gw_iter = iter(graph_w)
    max_R = 0
    for j, R, keep, tests, moment in raw_moments:
        require(R < P, f"graph {j} has R={R} >= P={P}")
        max_R = max(max_R, R)
        sub_tests = []
        for a, q, v, _ in tests:
            wi = next(gw_iter)
            if wi > 0:
                sub_tests.append((a, q, v, wi))
        if sub_tests:
            compare(moment, keep, sub_tests, penalty)
    require(next(gw_iter, None) is None, "unused graph weights")

    res_int = {a: SCALE_ODD * poly[a] - den * v for a, v in penalty.items()}
    D = (sum(-v * a.bit_count() for a, v in res_int.items() if v < 0) + den * SCALE_ODD - 1) // (den * SCALE_ODD)
    require(D == 0, f"odd deficit D={D} > 0")
    min_res_f = float(Fraction(min(res_int.values()), den * SCALE_ODD))
    return {"P": P, "M": M, "M_box": M_box, "max_R": max_R,
            "u_num": u_num, "l_num": l_num, "r2_num": r2_num, "rho1_num": rho1_num,
            "D": D, "min_odd_res": f"{min_res_f:.3e}"}, balls


def verify_lower_even(witness, odd_cert, even_cert, reps, index, sizes):
    _, _, equations, folds, _, _, _, source = witness
    P = int(odd_cert["P"])
    M = int(odd_cert["M"])
    require(int(even_cert["P"]) == P and int(even_cert["M"]) == M, "even/odd P,M mismatch")
    H = int(even_cert["H"])
    B = int(even_cert["B"])
    C = int(even_cert["C"])
    mults = even_cert["multipliers"]
    require(H > 0 and B > 0 and C > 0, "positive H,B,C")
    require((H + B + C) ** 2 <= 8 * B * C, "discriminant violation")

    # Reconstruct exact F from odd_cert's eq_w and type-4 rows
    F = Counter({1: -M})
    for (i, j, _), wi in zip(equations, odd_cert["eq_w"], strict=True):
        if wi:
            F[j] += wi
            F[i] -= wi
    pairs = []
    for i, (x, y, z) in enumerate(SITES_LOW):
        mate = (y + 1, x - 1, z)
        if x - y < 1 and mate in SITES_LOW:
            pairs.append((1 << i) | (1 << SITES_LOW.index(mate)))
    require(len(pairs) == 3, "type-4 pairs")
    for (mirror, mask, pattern, _), wi in zip(folds, odd_cert["fold_w"], strict=True):
        if mirror in (0, 1) or wi == 0:
            continue
        require(mirror == 4, "displaced mirror type")
        for subset in range(8):
            m = mask
            for i in _bits(subset):
                m ^= pairs[i]
            F[m] -= wi * (-1) ** ((subset & pattern).bit_count())

    full = Counter({3: -M * SCALE_EVEN * B})
    for m, w in F.items():
        for i in range(7):
            full[m ^ (1 << i)] -= SCALE_EVEN * w
    gains = Counter()
    seen = set()
    for idx, w in mults:
        require(type(idx) is int and type(w) is int and 0 <= idx < len(source) and idx not in seen, "multiplier entry")
        seen.add(idx)
        i, j, _ = source[idx]
        require(i > 0 and i.bit_count() % 2 == 0, "even source mask")
        if j:
            require(equivalent_low(i, j), "source congruence")
            full[i] += M * w
            full[j] -= M * w
        else:
            require(w >= 0 and i < (1 << 18), "nonnegative shell multiplier")
            gains[i] += w

    # Exact integer annulus-3 expectation over the 78 radius-3 bonds
    weights = np.ones(len(reps), dtype=object)
    edges = 0
    for z in itertools.product(range(-3, 4), repeat=3):
        if _norm(z) != 3:
            continue
        mask = sum(1 << i for i, p in enumerate(SHELL_LOW) if _adj(p, z))
        d = mask.bit_count()
        edges += d
        fac = np.array([P ** i * U ** (d - i) + P ** (d - i) * U ** i for i in range(d + 1)], dtype=object)
        weights *= fac[np.bitwise_count(reps & mask)]
    require(edges == 78, "annulus edge count")
    weights *= sizes.astype(object)

    def sym_eval(poly):
        sums = Counter()
        for m, c in poly.items():
            require(m.bit_count() % 2 == 0, "even poly")
            for perm in GROUP_LOW:
                sums[_move(m, perm)] += c
        vals = {}
        for m, c in sums.items():
            k = m % 128
            if k not in vals:
                vals[k] = np.zeros(len(reps), dtype=object)
            sgn = 1 - 2 * (np.bitwise_count(reps & (m >> 7)).astype(np.int32) % 2)
            vals[k] += sgn.astype(object) * int(c)
        return vals

    gain_vals = sym_eval({m << 7: w for m, w in gains.items()}).get(0, np.zeros(len(reps), dtype=object))
    gain_frac = Fraction(int(sum(weights * gain_vals)), 48 * SCALE_EVEN * int(sum(weights)))

    # Core conditional expectation tables
    tables = []
    for central in (0, 1):
        leaves = []
        for x in SITES_LOW[1:7]:
            mask = sum(1 << i for i, p in enumerate(SHELL_LOW) if _adj(x, p))
            require(mask.bit_count() == 5, "shell degree")
            k = np.bitwise_count(reps & mask) + central
            row = np.array([P ** (6 - j) * U ** j for j in range(7)], dtype=object)
            plus, minus = row[k], row[6 - k]
            leaves.append((plus + minus, plus - minus))
        tables.append(leaves)

    full[0] -= H * M * SCALE_EVEN
    total = np.zeros(len(reps), dtype=object)
    for k, v in sym_eval(full).items():
        cv = np.zeros(len(reps), dtype=object)
        for central, leaves in enumerate(tables):
            val = np.full(len(reps), (-1) ** (central * (k & 1)), dtype=object)
            for i, pair in enumerate(leaves, 1):
                val *= pair[(k >> i) & 1]
            cv += val
        total += cv * v
    zscale = 128 * (P * U) ** 18
    denom = 48 * M * SCALE_EVEN * zscale
    bound = np.array([-(int(-x) * GRID_EVEN // denom) for x in total], dtype=object)
    bound += -((-gain_vals * GRID_EVEN) // (48 * SCALE_EVEN))
    bound -= gain_frac.numerator * GRID_EVEN // gain_frac.denominator
    out = bound[index]
    for i, x in enumerate(SHELL_LOW):
        d = sum(_adj(x, z) for z in itertools.product(range(-3, 4), repeat=3) if _norm(z) == 3)
        require(d in (4, 5), "annulus shell deg")
        high, low = P ** d, U ** d
        v = out.reshape(-1, 2, 1 << i)
        a, b = v[:, 0, :].copy(), v[:, 1, :].copy()
        v[:, 0, :] = -((-high * a - low * b) // (high + low))
        v[:, 1, :] = -((-low * a - high * b) // (high + low))
    max_v = int(max(out))
    require(max_v < 0, f"even corner residual {max_v} >= 0")

    t_rat = Fraction(P - U, P + U)
    lo_frac = sum(t_rat ** j / j for j in range(1, 32, 2)) + Fraction(1, 6 * C)
    # Cross-check with 160-bit Arb!
    ctx.prec = 160
    a_arb = (arb(P) / arb(U)).log() / arb(2)
    lo_arb = a_arb + arb(1) / arb(6 * C)
    lo_16 = int(lo_frac * 10 ** 16)
    require(lo_arb > arb(lo_16) / arb(10 ** 16), "Arb lower bound cross-check")
    beta_lo_frac = Fraction(lo_16, 10 ** 16)
    require(lo_frac > beta_lo_frac, "strict lower rounding")
    return {
        "H": H, "B": B, "C": C, "annulus_gain_floor": gain_frac.numerator // gain_frac.denominator,
        "max_corner_V_grid": max_v, "beta_lo_16": f"0.{lo_16:016d}", "beta_lo_frac": beta_lo_frac,
    }


def verify_upper(ref, upper_cert, skip_bernstein=False):
    target = Fraction(upper_cert["bound"])
    ratio = Fraction(upper_cert["ratio"])
    require(0 < target < Fraction("0.22414723"), "upper target range")
    exp_lo = sum((2 * target) ** j / factorial(j) for j in range(34))
    require(1 < ratio < exp_lo, "ratio >= exp(2*bound)")
    ctx.prec = 160
    require(arb(ratio.numerator) / arb(ratio.denominator) < (arb(2) * arb(target.numerator) / arb(target.denominator)).exp(),
            "Arb exp upper check")

    # Build Fourier coefficients (pure shift OR sparse delta dict)
    coeff = {(i, j, k): c for i, j, k, c in ref["FREQUENCIES"]}
    require(len(coeff) == 366141, "direction count")
    if "delta" in upper_cert:
        for ks, dv in upper_cert["delta"].items():
            i, j, k = map(int, ks.split(","))
            require(type(dv) is int and i >= 0 and j >= 0 and k >= 0, "delta entry")
            coeff[(i, j, k)] = coeff.get((i, j, k), 0) + dv
        shift = int(upper_cert["remove"])
    else:
        shift = int(upper_cert["remove"])
        require(shift > 0, "positive shift")
        coeff[(0, 0, 0)] -= shift
    for (i, j, k), v in coeff.items():
        require(v == coeff.get((i, k, j), 0), "transverse symmetry")
    cls_int = defaultdict(int)
    for (i, j, k), v in coeff.items():
        cls_int[tuple(sorted((i, j, k)))] += v
    total = sum(ref["CLASS_SUMS"].values())
    require(total == 1833356545410, "reference normalization")
    if "expected_class_sums" in upper_cert:
        for k, v in cls_int.items():
            require(v == int(upper_cert["expected_class_sums"].get(",".join(map(str, k)), 0)), "class sum match")
    else:
        for k, v in cls_int.items():
            exp_v = ref["CLASS_SUMS"].get(k, 0) - (shift if k == (0, 0, 0) else 0)
            require(v == exp_v, f"class sum mismatch at {k}")

    boxes = []
    if not skip_bernstein:
        D_b = 10 ** 12
        t_b = 3 * D_b - isqrt(8 * D_b * D_b)
        for small, a, b in [(True, t_b - 1, D_b), (False, 5 * D_b - isqrt(24 * D_b * D_b) - 1, t_b)]:
            poly = ref["polynomial"](coeff, small)
            tbl = ref["lower_table"](poly, a, b, D_b)
            del poly
            cnt, dep = ref["splits"](tbl, small)
            del tbl
            boxes.append((cnt, dep))

    classes = {k[::-1]: Fraction(v, total) for k, v in cls_int.items() if v}
    delta_c = upper_cert["congruences"]
    tilt = upper_cert["orbit"]
    require(len(delta_c) == 91 and len(tilt) == 3236 and all(type(x) is int for x in delta_c + tilt), "upper data lengths")

    # Observable
    J = sum(max(c * j for j in ref["green"](d)) for d, c in classes.items()) / 10 ** 17
    C_k = (ratio ** 2 + 1) / (ratio ** 2 - 1)
    bits_p = defaultdict(Fraction)
    bits_p[0] = classes[(0, 0, 0)] - J * C_k
    bits_p[3] = J
    used = {(0, 0, 0)}
    for i, j in ref["PAIRS"]:
        d = ref["difference"](i, j)
        bits_p[2 ** i + 2 ** j] += classes[d]
        used.add(d)
    require(used == set(classes), "pair coverage")
    for (i, j, a), extra in zip(ref["EQUALITIES"], delta_c, strict=True):
        require(0 < i < 2 ** 25 and 0 < j < 2 ** 25 and i.bit_count() % 2 == 0, "even congruence mask")
        require(ref["congruence"](i) == ref["congruence"](j), "congruent words")
        w = Fraction(a + extra, 10 ** 12)
        bits_p[i] += w
        bits_p[j] -= w
    den = lcm(*(v.denominator for v in bits_p.values()))
    orb_sum = defaultdict(int)
    for order in ref["group"]():
        for mask, w in bits_p.items():
            orb_sum[ref["select"](mask, order)] += int(den * w)
    groups = [[] for _ in range(128)]
    for mask, w in orb_sum.items():
        groups[mask & 127].append((mask >> 7, w))
    D = den * 48

    # Shell classes & 32 PSD Gram matrices
    ids = [-1] * (1 << 18)
    orders = [tuple(i - 7 for i in p[7:]) for p in ref["group"]()]
    shells = []
    for h in range(len(ids)):
        if ids[h] != -1:
            continue
        imgs = {ref["select"](h, p) ^ fl for p in orders for fl in (0, (1 << 18) - 1)}
        for w in imgs:
            ids[w] = len(shells)
        shells.append((h, len(imgs)))
    require(len(shells) == 3236, "upper shell count")

    scale_u = 2 * 10 ** 16
    gram = [0] * 3236
    require(len(ref["GRAMS"]) == 32, "Gram count")
    for diag, h, encoded in ref["GRAMS"]:
        left, right, fixed = ref["front"](diag)
        labels, n_l = ref["gram_indices"](left, right, fixed, h)
        block = [[encoded[i] for i in row] for row in labels]
        ref["positive"](block)
        G = np.array(block, dtype=object)
        sz = len(block)
        pin = ref["place"](h, fixed)
        L = [ref["place"](i, left) for i in range(sz)]
        R = [ref["place"](i, right) for i in range(sz)]
        idx_m = [[ids[l | r | pin] for r in R] for l in L]
        U_m = np.array([[tilt[j] for j in row] for row in idx_m], dtype=object)
        for i in range(sz):
            U_m[i, i] += scale_u
        new_m = (U_m @ G) @ U_m.T
        for indices, entries in zip(idx_m, new_m.tolist()):
            for j, a in zip(indices, entries):
                require(type(a) is int, "integer Gram product")
                gram[j] += a
    H_u = scale_u ** 2 * ref["GRAM_SCALE"]

    links = [sum(2 ** j for j in range(18) if sum(ref["difference"](i, 7 + j)) == 1) for i in range(1, 7)]
    R, S = ratio.numerator, ratio.denominator
    weights = [R ** k * S ** (36 - k) for k in range(37)]
    min_m = None
    hmin = None
    for (h, sz), corr in zip(shells, gram):
        tr = ref["core_transform"](h, weights, links)
        O = sum(val * sum(a * (-1 if (h & m).bit_count() % 2 else 1) for m, a in row)
                for row, val in zip(groups, tr))
        num = H_u * sz * O - D * weights[0] * corr
        den_o = D * H_u * sz * tr[0]
        require(num > 0 and den_o > 0, f"upper shell {h} nonpositive")
        m_f = Fraction(num, den_o)
        if min_m is None or m_f < min_m:
            min_m = m_f
            hmin = h
    return {
        "beta_hi": str(upper_cert["bound"]), "beta_hi_frac": target, "ratio": upper_cert["ratio"],
        "shift": shift, "bernstein_boxes": boxes, "min_shell_h": hmin,
        "min_margin_1e12": int(min_m * 10 ** 12), "gram_count": 32, "congruence_count": 91,
    }


def run_tamper_suite(lower_raw, upper_raw, env, witness, ref, odd_cert, even_cert, upper_cert,
                     raw_moments, orbit_oh, reps, index, sizes, balls):
    import copy
    cases = []

    def expect_fail(name, fn):
        try:
            fn()
        except Exception as e:
            cases.append((name, True, type(e).__name__))
            return
        cases.append((name, False, "DID_NOT_FAIL"))

    # 1-2: Vendor SHA-256
    expect_fail("lower_vendor_sha", lambda: load_huebner_lower_helpers(lower_raw + b" "))
    expect_fail("upper_vendor_sha", lambda: load_huebner_upper_ref(upper_raw + b" "))
    # 3: Inflated u_num above Arb Q4 lower bound
    def t_u():
        c = copy.deepcopy(odd_cert); c["u_num"] = _arb_hi_int(balls["u"] * arb(W_DEN)) + 10
        verify_lower_odd(env, witness, c, raw_moments, orbit_oh, arb_balls_override=balls)
    expect_fail("lower_u_above_arb", t_u)
    # 4: Inflated l_num above Arb Q4 lower bound
    def t_l():
        c = copy.deepcopy(odd_cert); c["l_num"] = _arb_hi_int(balls["l"] * arb(W_DEN)) + 10
        verify_lower_odd(env, witness, c, raw_moments, orbit_oh, arb_balls_override=balls)
    expect_fail("lower_l_above_arb", t_l)
    # 5: Deflated r2_num below Arb Q4 upper bound
    def t_r2():
        c = copy.deepcopy(odd_cert); c["r2_num"] = _arb_lo_int(balls["r2"] * arb(W_DEN)) - 10
        verify_lower_odd(env, witness, c, raw_moments, orbit_oh, arb_balls_override=balls)
    expect_fail("lower_r2_below_arb", t_r2)
    # 6: Inflated rho1_num above 2t^2/(1+t^2)
    def t_rho1():
        c = copy.deepcopy(odd_cert); c["rho1_num"] += 10
        verify_lower_odd(env, witness, c, raw_moments, orbit_oh, arb_balls_override=balls)
    expect_fail("lower_rho1_above_exact", t_rho1)
    # 7: P <= R
    def t_p_le_r():
        c = copy.deepcopy(odd_cert); c["P"] = 1703404041737
        verify_lower_odd(env, witness, c, raw_moments, orbit_oh, arb_balls_override=balls)
    expect_fail("lower_P_le_R", t_p_le_r)
    # 8: Odd congruence tampered to even mask
    def t_eq_par():
        w = copy.deepcopy(witness); w[2][0] = [3, 5, w[2][0][2]]
        verify_lower_odd(env, w, odd_cert, raw_moments, orbit_oh, arb_balls_override=balls)
    expect_fail("lower_even_congruence_mask", t_eq_par)
    # 9: Negative fold weight
    def t_neg_fold():
        c = copy.deepcopy(odd_cert); c["fold_w"][0] = -1
        verify_lower_odd(env, witness, c, raw_moments, orbit_oh, arb_balls_override=balls)
    expect_fail("lower_negative_fold_weight", t_neg_fold)
    # 10: Zeroed path weights forcing D > 0
    def t_zero_paths():
        c = copy.deepcopy(odd_cert)
        c["path_ccw_w"] = [0] * len(c["path_ccw_w"])
        c["path_cw_w"] = [0] * len(c["path_cw_w"])
        c["path_diag_w"] = [0] * len(c["path_diag_w"])
        verify_lower_odd(env, witness, c, raw_moments, orbit_oh, arb_balls_override=balls)
    expect_fail("lower_odd_deficit_pos", t_zero_paths)
    # 9: Negative shell multiplier in even cert
    def t_neg_shell():
        c = copy.deepcopy(even_cert)
        _, _, _, _, _, _, _, src = witness
        for entry in c["multipliers"]:
            if src[entry[0]][1] == 0:
                entry[1] = -1
                break
        verify_lower_even(witness, odd_cert, c, reps, index, sizes)
    expect_fail("lower_even_neg_shell_mult", t_neg_shell)
    # 10: Even discriminant violation
    def t_disc():
        c = copy.deepcopy(even_cert); c["C"] -= 50000
        verify_lower_even(witness, odd_cert, c, reps, index, sizes)
    expect_fail("lower_even_discriminant", t_disc)
    # 11: Even H too small -> max_corner(V) >= 0
    def t_small_H():
        c = copy.deepcopy(even_cert); c["H"] -= 500
        verify_lower_even(witness, odd_cert, c, reps, index, sizes)
    expect_fail("lower_even_corner_pos", t_small_H)
    # 12: Upper ratio >= exp(2*bound)
    def t_ratio():
        c = copy.deepcopy(upper_cert); c["ratio"] = "2/1"
        verify_upper(ref, c, skip_bernstein=True)
    expect_fail("upper_ratio_too_large", t_ratio)
    # 13: Upper non-congruent mask pair
    def t_ucong():
        r2 = dict(ref); eq2 = list(ref["EQUALITIES"]); eq2[0] = (3, 15, eq2[0][2]); r2["EQUALITIES"] = eq2
        verify_upper(r2, upper_cert, skip_bernstein=True)
    expect_fail("upper_bad_congruence", t_ucong)
    # 14: Upper non-PSD Gram matrix
    def t_nonpsd():
        r2 = dict(ref); g2 = list(ref["GRAMS"]); d0, h0, enc0 = g2[0]; e2 = list(enc0); e2[0] = -1; g2[0] = (d0, h0, e2); r2["GRAMS"] = g2
        verify_upper(r2, upper_cert, skip_bernstein=True)
    expect_fail("upper_non_psd_gram", t_nonpsd)
    # 15: Upper lowered bound causing negative orbit residual
    def t_u_neg():
        c = copy.deepcopy(upper_cert); c["bound"] = "0.22410000"; c["ratio"] = "156549184426000/100000000000000"
        verify_upper(ref, c, skip_bernstein=True)
    expect_fail("upper_neg_orbit_residual", t_u_neg)
    # 16: Upper Bernstein failure (shift = 138M on base polynomial)
    def t_bern():
        c = copy.deepcopy(upper_cert); c["remove"] = 138000000; c.pop("delta", None)
        verify_upper(ref, c, skip_bernstein=False)
    expect_fail("upper_bernstein_fail", t_bern)

    n_pass = sum(ok for _, ok, _ in cases)
    for name, ok, err in cases:
        print(f"TAMPER {name}: {'REJECTED' if ok else 'FAILED'} ({err})", flush=True)
    require(n_pass == len(cases), f"tamper suite {n_pass}/{len(cases)}")
    return f"{n_pass}/{len(cases)}"


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled (do not use -O)")
    ap = argparse.ArgumentParser()
    ap.add_argument("--dyadic", type=str, default=str(ROOT / "dyadic"))
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--tamper", action="store_true")
    args = ap.parse_args()

    lower_raw = LOWER_VENDOR.read_bytes()
    upper_raw = UPPER_VENDOR.read_bytes()
    env, witness = load_huebner_lower_helpers(lower_raw)
    ref = load_huebner_upper_ref(upper_raw)

    odd_cert = load_json_auto(ROOT / "data" / "lower_odd_cert.json.gz")
    even_cert = load_json_auto(ROOT / "data" / "lower_even_cert.json.gz")
    upper_cert = load_json_auto(ROOT / "data" / "upper_cert.json")

    orbit_oh, reps, index, sizes = build_low_orbits()
    raw_moments = compute_all_graph_moments(lower_raw, Path(args.dyadic), args.workers)

    odd_res, balls = verify_lower_odd(env, witness, odd_cert, raw_moments, orbit_oh)
    even_res = verify_lower_even(witness, odd_cert, even_cert, reps, index, sizes)
    upper_res = verify_upper(ref, upper_cert, skip_bernstein=False)

    beta_lo = even_res["beta_lo_frac"]
    beta_hi = upper_res["beta_hi_frac"]
    width = beta_hi - beta_lo
    require(beta_lo > REF_5924_LO or beta_hi < REF_5924_HI, "did not beat #5924 endpoint")
    require(width < REF_5924_WIDTH, "did not strictly narrow #5924 width")

    tamper_str = "skipped"
    if args.tamper:
        tamper_str = run_tamper_suite(lower_raw, upper_raw, env, witness, ref,
                                      odd_cert, even_cert, upper_cert,
                                      raw_moments, orbit_oh, reps, index, sizes, balls)

    def fmt_frac(f, digits=16):
        sgn = "-" if f < 0 else ""
        af = abs(f)
        sc = (af.numerator * (10 ** digits)) // af.denominator
        ip, fp = divmod(sc, 10 ** digits)
        return f"{sgn}{ip}.{fp:0{digits}d}"

    # Canonical SUMMARY_JSON (exact rational decimal strings, truncated toward zero)
    lo_gain = beta_lo - REF_5924_LO
    hi_gain = REF_5924_HI - beta_hi
    w_gain = REF_5924_WIDTH - width
    summary = {
        "problem": "PC-90692",
        "block": "N8",
        "beta_lo": even_res["beta_lo_16"],
        "beta_hi": upper_res["beta_hi"],
        "width": fmt_frac(width, 16),
        "ref_5924_lo": "0.2189014190022251",
        "ref_5924_hi": "0.22414706",
        "ref_5924_width": "0.0052456409977749",
        "lo_gain_vs_5924": ("+" if lo_gain >= 0 else "") + fmt_frac(lo_gain, 16),
        "hi_gain_vs_5924": ("+" if hi_gain >= 0 else "") + fmt_frac(hi_gain, 16),
        "width_gain_vs_5924": fmt_frac(w_gain, 16),
        "lower_P": odd_res["P"],
        "lower_M": odd_res["M"],
        "lower_D": odd_res["D"],
        "lower_2d_box": odd_res["M_box"],
        "lower_q4_u_num": odd_res["u_num"],
        "lower_q4_l_num": odd_res["l_num"],
        "lower_q4_r2_num": odd_res["r2_num"],
        "lower_rho1_num": odd_res["rho1_num"],
        "lower_H": even_res["H"],
        "lower_B": even_res["B"],
        "lower_C": even_res["C"],
        "lower_max_V_grid": even_res["max_corner_V_grid"],
        "upper_ratio": upper_res["ratio"],
        "upper_shift": upper_res["shift"],
        "upper_bernstein_boxes": str(upper_res["bernstein_boxes"]),
        "upper_min_margin_1e12": upper_res["min_margin_1e12"],
        "upper_min_shell_h": upper_res["min_shell_h"],
        "upper_gram_count": upper_res["gram_count"],
        "upper_congruence_count": upper_res["congruence_count"],
        "tamper_tests_rejected": tamper_str,
    }
    print("SUMMARY_JSON " + json.dumps(summary, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
