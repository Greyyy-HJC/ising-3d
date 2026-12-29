"""Exact checks for proof.md. Requires only Python 3.9+ and its standard library."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import prod


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def reflect(x, v, twice_c=0):
    k, rem = divmod(2*dot(x, v)-twice_c, dot(v, v))
    require(rem == 0, "reflection not on lattice")
    return sub(x, tuple(k*a for a in v))


def check_layers():
    count = 0
    for sign in (-1, 1):
        v, u = (1, sign, 0), (1, -sign, 0)
        def point(j, l, z):
            m = 2*l + j % 2
            return ((j+m)//2, sign*((j-m)//2), z)
        for j, k in product(range(2, 10), repeat=2):
            for l, r in product(range(-4, 5), repeat=2):
                x, y = point(j, l, -1), point(k, r, 2)
                d = sub(x, reflect(y, v))
                require((dot(d, v), dot(d, u), d[2]) ==
                        (j+k, 2*(l-r) + j%2 - k%2, -3), "coset error")
                require((dot(d, v) - dot(d, u)) % 2 == 0, "parity")
                count += 1
    for j in range(1, 50):
        x = (j, 2, 3)
        for c in (0, -1):
            require(sub(x, reflect(x, (1, 0, 0), c))[0] == 2*j-c, "axis shift")
    print(f"PASS  diagonal layer pairs {count} and both axial offsets")


def check_signed_sum():
    # T_n(c)=cos(nt) for c=cos(t). The local weighted 2x2 PSD step
    # follows analytically from (1,1)H(1,1)^t >= 0.
    bad_individual = False
    count = 0
    for c in [Q(j, 16) for j in range(-16, 17)]:
        cosine = [Q(1), c]
        for n in range(2, 66):
            cosine.append(2*c*cosine[-1]-cosine[-2])
        w = [1-y for y in cosine]
        for n in range(1, 65):
            require(w[n] - (w[n-1]+w[n+1])/2 == cosine[n]*(c-1), "stencil")
            require(0 <= w[n] <= n*n*(1-c), "contact weights")
        for lam in (Q(-9, 10), Q(-1, 2), Q(0), Q(1, 3), Q(3, 4)):
            h = [lam**n for n in range(66)]  # PSD Hankel, negative odds allowed
            lhs = sum(h[n]*w[n] for n in range(4, 65))
            rhs = sum(h[n]*(w[n]-(w[n-1]+w[n+1])/2) for n in range(4, 65, 2))
            require(lhs >= rhs >= -(1-c)*sum(h[4:65:2]), "odd-layer control")
            bad_individual |= h[5] < 0
            count += 1
    require(bad_individual, "negative control was ineffective")
    print(f"PASS  compensated diagonal sum {count} tests, including negative odd layers")


def check_smear():
    for n in range(1, 24):
        # Exact coefficients for |D_n|^4 by autocorrelation.
        diff = Counter(a-b for a in range(n) for b in range(n))
        p = Counter()
        for i in diff:
            for j in diff:
                p[i+j] += diff[i]*diff[j]
        require(sum(p.values()) == n**4, "mass")
        require(min(p) == -2*(n-1) and max(p) == 2*(n-1), "support")
        require(p[0] <= n**3 and p[3*n] == 0, "cancellation")
        require(p[0]-p[1] == n, "sine moment")
    d = 2**27
    require(2*216*11**5 < d, "record oscillation")
    for h in range(40, 10001):
        for dimension in (1, 2):
            k = (h//2)//(2*dimension)
            require(12*k >= h and 5*(h//2-k*dimension) >= h, "transfer depth")
    # One-step negative control for the shift. Centering at zero
    # would retain the contact term.
    require(p[0] > 0, "zero shift did not reveal contact")
    print("PASS  23 exact smear laws, contact cancellation and record constants")


def check_fold():
    mat = ((1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1), (-1, 1, 1, -1))
    require(all(dot(r, s) == 4*(i == j)
                for i, r in enumerate(mat) for j, s in enumerate(mat)), "orthogonality")
    require(tuple(sum(c) for c in zip(*mat)) == (2, 2, 2, -2), "majorant")
    def fold(s):
        return tuple(dot(row, s)//2 for row in mat)
    for s in product((-1, 1), repeat=4):
        a, b, c, d = s
        u, v, w, z = fold(s)
        require(fold((c, d, a, b)) == (u, -v, w, -z), "mirror 1")
        require(fold((b, a, d, c)) == (u, v, -w, -z), "mirror 2")
        require(fold((a, c, b, d)) == (u, w, v, z), "swap")
    patterns = ((0, 1, 2, 3), (0, 0, 1, 1), (0, 1, 0, 1), (0, 0, 0, 0))
    count = 0
    for pattern in patterns:
        states = [fold(tuple(s[i] for i in pattern))
                  for s in product((-1, 1), repeat=max(pattern)+1)]
        for powers in product((0, 1, 2), repeat=4):
            require(sum(prod(a**k for a, k in zip(v, powers)) for v in states) >= 0,
                    "negative orbit moment")
            count += 1
        if max(pattern) == 3:
            require(sum(-prod(v) for v in states) < 0, "unsigned row negative control")
    print(f"PASS  folded transform, {count} orbit moment patterns, unsigned-row control")


if __name__ == "__main__":
    check_layers()
    check_signed_sum()
    check_smear()
    check_fold()
    print("Finite algebra only. Infinite-volume and analytic arguments require review.")
