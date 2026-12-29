"""Optional checks against enumeration and an independent site-by-site elimination."""
from fractions import Fraction
from math import gcd

import numpy as np

from check import pair, require, upstream

P, U, _, _, _ = upstream()
p, q = P//gcd(P, U), U//gcd(P, U)


def brute(w, d, n):
    coords = [(x,y,z) for z in range(2*n) for y in range(d) for x in range(w)]
    bonds = [(i,j) for i,a in enumerate(coords) for j,b in enumerate(coords)
             if i < j and sum(abs(x-y) for x,y in zip(a,b)) == 1]
    left, right = [coords.index((w//2, d//2, z)) for z in [n-1,n]]
    numerator = denominator = 0
    for x in range(1 << len(coords)):
        nminus = sum((x >> u ^ x >> v) & 1 for u, v in bonds)
        term = p**(len(bonds)-nminus) * q**nminus
        denominator += term
        numerator += (-1 if (x >> left ^ x >> right) & 1 else 1) * term
    return Fraction(numerator, denominator)


def sweep(prime, signed):
    # Direct site elimination, without reflection. Each new site is bit zero.
    # All products are below prime^2 and all sums below 2^15*prime.
    require(prime**2 < 2**63 and 2**15 * prime < 2**63, 'signed 64-bit range')
    ids = np.arange(1 << 15, dtype='int64')
    z = np.zeros(1 << 15, dtype='int64')
    z[0] = 1
    for j in range(120):
        x, y, k = j % 3, (j//3) % 5, j//15
        out = np.zeros_like(z)
        for new in range(2):
            arr = z.copy()
            for dist, use in [(1,x), (3,y), (15,k)]:
                if use:
                    same = ((ids >> (dist-1)) & 1) == new
                    arr = (arr * np.where(same, p % prime, q % prime)) % prime
            dst = out[new::2]
            dst[:] = (arr[:1 << 14] + arr[1 << 14:]) % prime
            if signed and j in [52,67] and new:
                dst[:] = (-dst) % prime
        z = out
    return int(z.sum() % prime)


if __name__ == '__main__':
    for w, d, n in [(1,2,2), (2,2,1), (3,2,1), (3,1,2)]:
        require(brute(w,d,n) == pair(P,U,w,d,n), 'brute enumeration')
        print('enumeration agrees', w, d, 2*n)
    g = pair(P,U)
    for prime in [1000000007, 1000000009, 998244353]:
        direct = (sweep(prime, True) * pow(sweep(prime, False), -1, prime)) % prime
        require(direct == g.numerator * pow(g.denominator, -1, prime) % prime, 'modular sweep')
        print('120-site sweep agrees', prime, direct)
