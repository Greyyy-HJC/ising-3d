"""Exact diagnostics for the all-order response bounds. Python 3.10+, no packages."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, isqrt


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def tangent(n):
    # tan' = 1+tan^2
    t = [F(1)]
    for j in range(1, n+1):
        t.append(sum(t[k]*t[j-1-k] for k in range(j))/(2*j+1))
    return t


def derivative(D):
    result = [0]*(len(D)+1)
    for j, a in enumerate(D):
        if j:
            result[j-1] += j*a
        result[j+1] -= (j+2)*a
    return result


def bernstein(P):
    # Power basis to Bernstein on [0,1].
    n = len(P)-1
    return [sum(F(comb(j,k)*P[k],comb(n,k)) for k in range(j+1)) for j in range(n+1)]


def kernels(t):
    D = [[1]]
    for n in range(1, 7):
        D.append(derivative(D[-1]))
    check(D[2] == [-2,0,6] and D[3] == [0,16,0,-24], 'second and third derivatives')
    check(D[4] == [16,0,-120,0,120], 'fourth derivative')
    check(bernstein(D[5][1::2]) == [-272,208,-32], 'fifth derivative')
    check(bernstein(D[6][::2]) == [-272,960,-608,64], 'sixth derivative')
    check([F(D[4][j],16) + (D[2][j] if j<3 else 0) + (j==0)
           for j in range(5)] == [0,0,-F(3,2),0,F(15,2)], 'one-crossing integrand')
    for n, bound in [(3,8),(4,16),(5,272),(6,960),(7,factorial(8))]:
        ratio = F(bound**2,factorial(2*n+1))/t[n]
        check(ratio < (F(1,4) if n<7 else 1), 'derivative budget')
        check(F(3*n,5)-1-ratio >= F(n,8), 'mixed test')
    check(25*9**2 < 8*16*17, 'factorial ratio at n=7')
    for n in range(2, len(t)):
        # Coefficients in the basis P_j. Check both midpoint conditions.
        L = [n-1,-n]+[0]*(n-2)+[1]
        J = L.copy()
        if n >= 3:
            for i,v in enumerate((1,-2,1)):
                J[i] -= F(n*v,48)
        for test in (L,J):
            check(sum(test)==0 and sum((j+1)*v for j,v in enumerate(test))==0,
                  'midpoint constraints')
            check(test[0]>0 and test[-1]>0 and max(test[1:-1])<=0, 'sign variation')
    print(f'Derivatives, budgets and midpoint identities passed through n={len(t)-1}.')


def spin_profile(edges):
    # Each edge state is exp(2K)=1,2,5. Retain a common normalization.
    weights = [0]*5
    for spin in product((-1,1),repeat=4):
        w = 1
        for (i,j),coupling in zip(combinations(range(4),2),edges):
            if spin[i] == spin[j]:
                w *= coupling
        weights[spin.count(1)] += w
    check(weights==weights[::-1], 'spin reversal')
    return tuple(weights)


def responses(w, t, order):
    total = sum(w)
    raw = [F(sum(v*(2*j-4)**(2*k) for j,v in enumerate(w)),total)
           for k in range(order+2)]
    cumulant = [F(0)]
    for k in range(1,order+2):
        cumulant.append(raw[k]-sum(comb(2*k-1,2*j-1)*cumulant[j]*raw[k-j]
                                   for j in range(1,k)))
    Q = [(-1)**j*cumulant[j+1]/(factorial(2*j+1)*t[j]*cumulant[1])
         for j in range(order+1)]
    return cumulant[1]/4, Q


def sqrt_interval(x, scale=10**14):
    j = isqrt((x.numerator*scale**2)//x.denominator)
    return F(j,scale), F(j+1,scale)


def edge_upper(w):
    # Z(i h)=4 w4 z^2 + 2 w3 z + w2 - 2 w4, z=cos(2h).
    w4,w3,w2 = w[:3]
    disc = w3**2 - 4*w4*(w2-2*w4)
    check(disc >= 0, 'real zeros')
    low = (-w3+sqrt_interval(F(disc))[0])/(4*w4)
    check(-1 <= low < 1, 'cosine bracket')
    # A lower bound on pi follows from Machin's formula with alternating sums.
    def atan_partial(d,m):
        return sum(F((-1)**k,(2*k+1)*d**(2*k+1)) for k in range(m))
    pi_lo = F(314159265358979,10**14)
    check(16*atan_partial(5,12)-4*atan_partial(239,5)>pi_lo, 'pi lower bound')

    def upper_cos(x):
        x2 = x*x
        s = term = F(1)
        for k in range(1,13):
            term *= -x2/((2*k)*(2*k-1))
            s += term
        return s

    # Find a rational upper bound on b=2 theta/pi. Only the final
    # one-sided check is needed, so no floating-point inverse cosine enters.
    lo, hi = 0, 10**10
    while lo+1<hi:
        mid = (lo+hi)//2
        if upper_cos(pi_lo*F(mid,10**10)) <= low:
            hi=mid
        else:
            lo=mid
    b = F(hi,10**10)
    check(upper_cos(pi_lo*b)<=low or b==1, 'certified edge bracket')
    return b


def exp_bounds(z):
    check(0<=z<=6, 'exponential range')
    # Bound the remaining positive Taylor series by a geometric series.
    s = term = F(1)
    for k in range(1,39):
        term *= z/k
        s += term
    return s, s+term*z/(39-z)


def real_test(w,chi,a_sq):
    a_lo,a_hi = sqrt_interval(a_sq)
    for u in (F(1,4), F(1), F(3)):
        z = exp_bounds(2*a_lo*u)[0]
        # The magnetization increases with real field by nonnegative variance.
        m_lo = sum((2*j-4)*c*z**j for j,c in enumerate(w))/(4*sum(c*z**j for j,c in enumerate(w)))
        e_hi = exp_bounds(2*u)[1]
        check(m_lo > chi*a_hi*(e_hi-1)/(e_hi+1),'real comparison')


def graph_tests(t,order=12):
    profiles = Counter(spin_profile(edges) for edges in product((1,2,5),repeat=6))
    total = sum(profiles.values())
    coupled = rejected = 0
    for w,count in profiles.items():
        chi,Q = responses(w,t,order)
        if chi==1:
            check(count==1 and Q==[1]*(order+1), 'independent equality')
            continue
        coupled += count
        b_hi = edge_upper(w)
        # Deliberately corrupt the exponent in the lower estimate.
        rejected += count * any(Q[n]<Q[1]**(n+1) for n in range(2,order+1))
        check(chi**2 < Q[1], 'saturation bound')
        check(b_hi**2 * Q[1] < 1, 'edge n=1')
        for n in range(2,order+1):
            check(Q[1]**n < Q[n] and b_hi**(2*n)*Q[n]<1,'two sharp bounds')
            # Exact mixed lower test at fixed rational rescalings.
            if n>=3:
                for x in (F(1,2),F(1),F(3,2),F(2)):
                    test = Q[n]/Q[1]**n - x**n - n*x**(n-2)*(
                        x-x**2 + (Q[2]/Q[1]**2-2*x+x*x)/48)
                    check(test>0,'mixed test')
            # The positive root of 47 x^2-46 x-Q2/Q1^2=0.
            x_hi = (46+sqrt_interval(46**2+188*Q[2]/Q[1]**2)[1])/94
            check(Q[n]/Q[1]**n>x_hi**n,'exponential propagation')
        real_test(w,chi,1/Q[1])
    print(f'Four-site models={total}, distinct profiles={len(profiles)}, coupled={coupled}.')
    print(f'Coefficient tests through order {2*order+2}, real-field points per coupled model=3.')
    check(rejected>0, 'failed to reject a wrong normalization')
    print(f'Negative control: replacing Q1^n by Q1^(n+1) fails in {rejected} models.')


if __name__ == '__main__':
    t = tangent(40)
    kernels(t)
    graph_tests(t)
    print('Exact finite diagnostics passed. They do not replace the analytic proof.')
