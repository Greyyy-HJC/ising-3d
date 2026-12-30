"""Finite checks of the recurrence, including its uniform starting range."""
from math import log, exp, ceil, log1p
from fractions import Fraction as Q
def check_parameters(d, C0, C1, K):
    q = 1 - d/2
    p = ceil(log(16 * C1*C1) / (-2 * log(q)))
    # Compute with logarithms to include weak input exponents.
    assert 8*C1*C1 * exp(2*p*log(q)) <= .5 + 1e-13
    z0 = 100.0
    # z=log X.  Require log(2k sqrt X ell(X)^p) <= (1-3d/4) log X.
    # Choosing z>=8p/d makes the difference thereafter increasing.
    while (z0 < 8*p/d or log(C0/(4*C1)) + p*log1p(z0) > d*z0/4
           or z0*d/4 < max(log(K), 1.0)):
        z0 *= 2
    a = log(C0)+(0.5-d)*z0
    k = a - log(8*C1)
    for factor in (1, 1.01, 2, 10, 100, 1e3):
        z = z0 * factor
        raw = k + .5*z + p*log1p(z)
        assert raw >= log(K)
        y = raw + log(2)
        assert y <= z-log(K) and 1+y <= q*(1+z)
        ratio = 8*C1*C1 * exp(2*p*(log1p(y)-log1p(z))) + .25
        assert ratio <= .75000001
for d in (0.25, 0.1, 0.03, 0.001, 0.0001):
    for C0 in (1, 5, 500):
        for C1 in (1, 9, 1000):
            for K in (10, 1000, 1000000):
                check_parameters(d, C0, C1, K)
# The exact exponent recurrence before passing to the logarithmic endpoint.
for den in range(4, 1001):
    exponent = Q(1, den)
    for _ in range(10):
        u = 1/(1+2*exponent)
        new = 2*exponent*u
        assert new == 1-u and exponent < new < Q(1, 2)
        exponent = new
print('810 logarithmic induction checks and 9970 exact exponent steps passed.')
