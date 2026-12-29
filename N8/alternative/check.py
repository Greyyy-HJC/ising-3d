#!/usr/bin/env python3
"""Verify the incremental Ising N8 bound with integer and rational arithmetic."""
from fractions import Fraction as F
from math import gcd
from pathlib import Path
from hashlib import sha256
import gzip
import json


def require(test, why):
    if not test:
        raise ArithmeticError(why)


def upstream():
    base = Path(__file__).resolve().parent / 'upstream'
    for line in (base/'data/SHA256SUMS').read_text().splitlines():
        digest, name = line.split()
        require(sha256((base/name).read_bytes()).hexdigest() == digest, name)
    data = base/'data'
    odd = json.loads(gzip.decompress((data/'lower_odd_cert.json.gz').read_bytes()))
    even = json.loads(gzip.decompress((data/'lower_even_cert.json.gz').read_bytes()))
    upper = json.loads((data/'upper_cert.json').read_bytes())
    require((odd['P'], even['P'], odd['M'], even['M']) ==
            (1703473200000, 1703473200000, 5000000000, 5000000000), 'wrong coupling')
    require((even['H'], even['B']) == (21354416, 46846574), 'wrong H or B')
    return odd['P'], 1 << 40, even['H'], even['B'], F(upper['bound'])


def pair(P, U, w=3, d=5, n=4):
    """Central bond between reflected n-layer slabs. Every bond occurs once."""
    p, q = P // gcd(P, U), U // gcd(P, U)
    area = w*d
    count = 1 << area
    bonds = [(y*w+x, (y+dy)*w+x+dx)
             for y in range(d) for x in range(w)
             for dx, dy in [(0,1), (1,0)] if y+dy < d and x+dx < w]
    require(len(bonds) == 2*w*d-w-d, 'layer bond count')
    power = [p**k*q**(len(bonds)-k) for k in range(len(bonds)+1)]
    plane = [power[sum((((s >> i) ^ (s >> j)) & 1) == 0 for i, j in bonds)]
             for s in range(count)]

    def step(vec):
        vec = vec.copy()
        for i in range(area):
            t = 1 << i
            for u in range(count):
                if not u & t:
                    a, b = vec[u], vec[u+t]
                    vec[u], vec[u+t] = p*a+q*b, q*a+p*b
        return vec

    half = plane.copy()
    for _ in range(n-1):
        half = [x*y for x, y in zip(step(half), plane)]
    center = 1 << ((d//2)*w+w//2)
    signed = [-a if s & center else a for s,a in enumerate(half)]

    def quad(x):
        return sum(a*b for a, b in zip(x, step(x)))

    return F(quad(signed), quad(half))


def down(q, places):
    m = 10**places
    n = (q.numerator*m) // q.denominator
    return f'{n//m}.{n%m:0{places}d}'


def main():
    P, U, H, B, upper = upstream()
    t = F(P-U, P+U)
    require(pair(P,U,1,1,1) == t, 'single-bond check')
    require(pair(P,U,2,1,1) == (t+t**3)/(1+t**4), 'square check')
    g0 = pair(P,U)
    require(F('0.28591863097332') < g0 < F('0.28591863097333'), 'box transfer')
    require(0 < g0 < 1 and B-2*H-2*B*g0-B*g0*g0 < 0, 'derivative')
    c = (H+B*g0)*(1-g0)/(1+g0)
    # Integrated odds inequality, retaining direct-bond growth.
    # -log(1-z)/2 > z/2 + z^2/4 for 0 < z < 1.
    z = 1/(3*c)
    require(0 < z < 1, 'log domain')
    a_lo = sum(t**j/j for j in range(1,32,2))
    lower = a_lo + z/2 + z*z/4
    lo = F('0.2189015682422764')
    old = F('0.2189015673779447')
    require(old < lo < lower < upper == F('0.224147034'), 'claimed interval')
    print('g_box >', down(g0, 14))
    print('C_box <', c.numerator//c.denominator+1)
    print('rational lower estimate >', down(lower, 19))
    print('certified interval:', down(lo, 16), '< beta_c <', down(upper, 9))
    print('width:', down(upper-lo, 16))
    print('gain over #10616:', down(lo-old, 16))


if __name__ == '__main__':
    main()
