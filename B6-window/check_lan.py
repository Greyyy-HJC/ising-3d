"""Exact diagnostics of the guarded-block entropy identities in experiment.md.

Python 3.11+, standard library. Each expression for KL is multiplied by the
integer mass of its first law. Identities are checked as formal sums of logs,
using only integer operations. Decimals are for reporting and extra checks.
"""
from collections import Counter, defaultdict
from decimal import Decimal as D, localcontext
from functools import cache
from itertools import product
from math import prod


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def logterm(expr, weight, n):
    """Add weight times log(n). Splitting 2 and 5 suffices for our tilt."""
    require(n >= 1, "nonpositive logarithm argument")
    for p in (2, 5):
        while n % p == 0:
            expr[p] += weight
            n //= p
    if n != 1:
        expr[n] += weight


def is_zero(*terms):
    total = Counter()
    for sign, expr in terms:
        for v, c in expr.items():
            total[v] += sign * c
    return not any(total.values())


@cache
def ln(n):
    return D(n).ln()


def value(expr, mass):
    return sum((c * ln(n) for n, c in expr.items() if c), D(0)) / mass


def kl(p, q):
    """For positive integer tables, compute sum(p) times KL(p/sum(p)||q/sum(q))."""
    require(p.keys() == q.keys(), "different supports")
    out = Counter()
    for x, w in p.items():
        logterm(out, w, w)
        logterm(out, -w, q[x])
    total = sum(p.values())
    logterm(out, total, sum(q.values()))
    logterm(out, -total, total)
    return out


def run(shape, columns, direction):
    sites = list(product(*(range(d) for d in shape)))
    blocks = [tuple(i for i, x in enumerate(sites) if x[0] in xs) for xs in columns]
    inside = set().union(*blocks)
    guard = tuple(i for i in range(len(sites)) if i not in inside)
    owner = {i: b for b, block in enumerate(blocks) for i in block}
    bonds = []
    boundary = [set() for _ in blocks]
    for i, x in enumerate(sites):
        for j, y in enumerate(sites[:i]):
            delta = [abs(a-b) for a, b in zip(x, y)]
            if sum(delta) == 1:
                a = direction[delta.index(1)]
                bonds.append((i, j, a))
                if i in inside and j in inside:
                    require(owner[i] == owner[j], "unguarded interior bond")
                elif i in inside or j in inside:
                    k, g = (i, j) if i in inside else (j, i)
                    boundary[owner[k]].add(g)

    # mu has beta=log 2. The true law changes the couplings everywhere by
    # h=2 log(5/4) direction. The candidate tilt uses only centers in 'inside'.
    # Thus an interior edge gets two half-bond contributions and a crossing
    # edge only one. The constant 20**C clears denominators, independently of
    # the spins, in each multiplier (5/4)**score.
    def tilt(c, score):
        return 5**(c+score) * 4**(c-score)

    c_global = 2 * sum(abs(a) for _, _, a in bonds)
    c_local = sum(abs(a)*((i in inside)+(j in inside)) for i, j, a in bonds)
    tables = [dict() for _ in range(3)]
    fibers = defaultdict(list)
    scores, site_sums = {}, {}
    for spin in product((-1, 1), repeat=len(sites)):
        w = 4**sum(spin[i] == spin[j] for i, j, _ in bonds)
        # Compute the site score and the bond score by different formulas.
        site = [0]*len(sites)
        global_score = layer = 0
        for i, j, a in bonds:
            term = a*spin[i]*spin[j]
            site[i] += term
            site[j] += term
            global_score += 2*term
            if (i in inside) != (j in inside):
                layer += term
            elif i not in inside:
                layer += 2*term
        x = sum(site[i] for i in inside)
        require(x + layer == global_score, "wrong crossing or guard term")
        scores[spin] = x
        site_sums[spin] = tuple(sum(site[i] for i in block) for block in blocks)
        fibers[tuple(spin[i] for i in guard)].append(spin)
        for q, y in zip(tables, (w, w*tilt(c_local, x), w*tilt(c_global, global_score))):
            q[spin] = y

    mu, tilted, nu = tables
    mass = sum(nu.values())
    kl_all = kl(nu, mu)
    outside = [dict() for _ in tables]
    conditional = Counter()
    residual = Counter()
    mean = Counter()
    normalizer = Counter()
    # Keep a representative kernel at each adjacent boundary assignment.
    seen = {}
    remote_checks = 0
    for e, states in fibers.items():
        group = [{x: q[x] for x in states} for q in tables]
        masses = [sum(p.values()) for p in group]
        for out, total in zip(outside, masses):
            out[e] = total
        w, t, v = group
        conditional.update(kl(v, w))
        residual.update(kl(v, t))
        score_mass = sum(v[x]*scores[x] for x in states)
        logterm(mean, score_mass, 5)
        logterm(mean, -score_mass, 4)
        logterm(normalizer, masses[2], masses[1])
        logterm(normalizer, -masses[2], masses[0])
        logterm(normalizer, -c_local*masses[2], 20)

        # Center each block score at its conditional mean given the guards.
        # Multiplication by masses[0] clears the denominators. The centered
        # tilt gives the same conditional law, since the shift is guard-only.
        first = [sum(w[x]*site_sums[x][j] for x in states) for j in range(len(blocks))]
        variances = joint_variance = 0
        undo = [0]*len(blocks)
        for x in states:
            centered = [masses[0]*s-f for s, f in zip(site_sums[x], first)]
            joint_variance += w[x]*sum(centered)**2
            variances += w[x]*sum(y*y for y in centered)
            # Undo just the local tilt. The common scalar independent of
            # the spins in the interiors is immaterial in a zero identity.
            corrected = t[x]*tilt(c_local, -scores[x])
            for j, y in enumerate(centered):
                undo[j] += y*corrected
        require(not any(undo), "conditional centering after undoing the tilt")
        require(joint_variance == variances, "conditional centered variance")

        # Conditional laws must factor over interiors, for all three laws.
        # Pointwise multiplication of likelihood ratios certifies additivity
        # of their conditional KL divergences after taking expectations.
        for model, (p, total) in enumerate(zip(group, masses)):
            marginals = []
            for j, block in enumerate(blocks):
                m = Counter()
                for x in states:
                    m[tuple(x[i] for i in block)] += p[x]
                marginals.append(m)
                hood = tuple(states[0][i] for i in sorted(boundary[j]))
                key = model, j, hood
                if key in seen:
                    prev, norm = seen[key]
                    require(all(m[s]*norm == prev[s]*total for s in m), "remote guard effect")
                    remote_checks += 1
                else:
                    seen[key] = m, total
            for x in states:
                right = prod(m[tuple(x[i] for i in block)]
                             for m, block in zip(marginals, blocks))
                require(p[x]*total**(len(blocks)-1) == right, "conditional dependence")

    edge_kl = kl(outside[2], outside[0])
    require(is_zero((1, kl_all), (-1, edge_kl), (-1, conditional)), "KL chain rule")
    require(is_zero((1, residual), (-1, conditional), (1, mean), (-1, normalizer)),
            "wrong conditional tilt identity")
    require(not is_zero((1, residual), (-1, conditional), (1, mean), (1, normalizer)),
            "negative control with reversed log normalizer")
    require(abs(value(normalizer, mass)) > D("1e-20"), "ineffective sign control")
    full, outer, cond, rem = [value(y, mass) for y in (kl_all, edge_kl, conditional, residual)]
    require(0 < outer < full and 0 < cond < full and 0 < rem < cond, "KL ordering")
    require(abs(full-outer-cond) < D("1e-50"), "decimal cross-check")
    print(f"{shape}, {len(blocks)} blocks, {len(mu)} states, {len(fibers)} guard assignments")
    print(f"  full={full:.10f} guard={outer:.10f} conditional={cond:.10f} residual={rem:.10f}")
    return remote_checks


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 70
        n = run((3, 2, 2), [(0,), (2,)], (1, -1, 0))
        n += run((6, 2, 1), [(0, 1), (4,)], (-1, 0, 1))
        n += run((5, 2, 1), [(0,), (2,), (4,)], (1, 0, -1))
        require(n > 0, "no remote guards tested")
        print(f"Identical conditional kernels under remote guard changes: {n}.")
        print("Exact KL chain, conditional tilt, half-bond and product identities passed.")
        print("Conditional centering and variance additivity passed for every guard assignment.")
        print("All three reversed-sign controls were rejected. Finite checks only.")
