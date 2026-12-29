"""Exact finite checks for pressure normalization, score projection and the surface estimate."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


def dot(x, y):
    return sum(i*j for i, j in zip(x, y))


def check_torus():
    # Side two has two parallel instances of each undirected pair per axis.
    # The positive-direction convention exactly counts both.
    V = range(8)
    dirs = (1, 2, 4)
    records = []
    for spins in product((-1, 1), repeat=8):
        bonds = [tuple(spins[x]*spins[x ^ d] for d in dirs) for x in V]
        total = tuple(map(sum, zip(*bonds)))
        same = (24+sum(total))//2
        records.append((spins, bonds, total, same))
    count = 0
    for q in [Q(1), Q(3, 2), Q(8, 5), Q(3)]:
        # q = exp(2 beta). Work with normalized weights q^#agreements.
        weights = [q**same for _, _, _, same in records]
        norm = sum(weights)
        lower = (2*q**3 / (q**6+1))**4
        kappas = set()
        for u in [(1,-1,0), (0,1,-1), (2,-1,-1), (1,2,-3)]:
            second = mean = covsum = direct_second = Q(0)
            joint = defaultdict(lambda: [Q(0), Q(0), Q(0)])
            for w, (spins, bonds, total, _) in zip(weights, records):
                score = dot(total, u)
                # Direct tilt variable y=e^(2t), derivative with respect to t.
                power = sum(u[i]*((8+total[i])//2) for i in range(3))
                require(2*power == score, "bond factor")
                direct_second += w*4*power*power
                mean += w*score
                second += w*score**2
                covsum += w*dot(bonds[0], u)*sum(dot(b, u) for b in bonds)
                key = tuple(spins[x] for x in (0,1,2,3))
                joint[key][0] += w
                joint[key][1] += w*score
                joint[key][2] += w*2*power
            require(mean == 0, "isotropic centering")
            require(second == 8*covsum == direct_second, "pressure Hessian and covariance")
            kappa = covsum/norm/dot(u,u)
            require(kappa >= lower, "checkerboard lower bound")
            kappas.add(kappa)
            info = sum(b*b/a for a,b,_ in joint.values())/norm
            require(0 < info <= second/norm, "projection contraction")
            require(all(b == c for _, b, c in joint.values()), "score from tilted marginal")
            count += 1
        require(len(kappas) == 1, "permutation symmetry on traceless plane")
    print(f"PASS  {count} rational torus tests, all 256 states, scores and pressure normalization")


def check_independent():
    # At beta=0 projection of a centered bond onto the window deletes
    # any bond that has at least one endpoint outside the window.
    for s in range(1, 8):
        n = 2*s+1
        weights = defaultdict(int)
        for x in product(range(-s-1, s+2), repeat=3):
            for i, ui in enumerate((1, 2, -3)):
                for sign in (-1, 1):
                    other = tuple(x[k]+sign*(k == i) for k in range(3))
                    if max(map(abs, x+other)) <= s:
                        weights[tuple(sorted((x, other)))] += ui
        info = Q(sum(a*a for a in weights.values()), 4)
        require(info == 14*(n-1)*n*n, "exact iid information")
        require(14*n**3-info == 14*n*n, "sharp surface term")
    print("PASS  independent spins, exact nonzero surface deficit for 7 cubes")


def check_shells():
    # (s+min(k,l))^2/(k+l)^3 summed by depth. Up to absolute constants
    # this bounds the RP image pairing for each of the six pyramids.
    for s in range(1, 26):
        H = s*s
        total = Q(0)
        for n in range(2, 2*H+1):
            lo, hi = max(1,n-H), min(n-1,H)
            a = sum((s+min(k,n-k))**2 for k in range(lo,hi+1))
            require(a <= 2*n*(s*s+n*n), "depth grouping")
            total += Q(a,n**3)
        require(total <= 6*s*s, "surface budget")
    for s in range(1, 5):
        for z in product(range(-6,7), repeat=3):
            n = 2*s+1
            overlap = 1
            for i in z:
                overlap *= max(n-abs(i), 0)
            require(n**3-overlap <= 3*n*n*max(map(abs,z)), "window error")
    print("PASS  25 pyramid budgets and 8788 window displacements")


def check_mirrors():
    # Swapping the two axes negates the contrast. The actual diagonal
    # layer phases have the parity offsets j mod 2 and k mod 2.
    for j,k in product(range(2,12), repeat=2):
        for l,r in product(range(-5,6), repeat=2):
            for sign in (-1,1):
                def point(a,b):
                    m = 2*b + a%2
                    return ((a+m)//2, sign*((a-m)//2))
                x,y = point(j,l), point(k,r)
                v,w = (1,sign), (1,-sign)
                image = (-sign*y[1], -sign*y[0])
                sep = tuple(i-h for i,h in zip(x,image))
                require(dot(sep,v) == j+k, "normal")
                require(dot(sep,w) == 2*(l-r)+j%2-k%2, "odd layer")
    require(2*216*11**5 < 2**27, "record budget")
    print("PASS  24200 diagonal layer pairs and record budget")


if __name__ == "__main__":
    check_mirrors()
    check_torus()
    check_independent()
    check_shells()
    print("Finite checks only. The general inequalities require mathematical review.")
