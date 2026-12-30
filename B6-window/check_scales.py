"""Exact checks of the exponent bookkeeping in (16), (18), (22) and (25).
Analytic inequalities in the paper cover all real exponents.
"""
from fractions import Fraction as Q
from itertools import product

def require(statement):
    if not statement:
        raise ArithmeticError("exponent check failed")

for i in range(1, 1001):
    d = Q(i,1000)
    l, r, s, alpha = d/1000, d/40, Q(1,4), d/36
    m, w = -Q(3,2)+l, 5*l
    terms = [w-r/2, w+3*r+(r-s)*d, w+3*r+m+3*s,
             w+m+6*r, w+m*alpha/2, w+s-1]
    bounds = [-Q(75,10000)*d,-Q(145,1000)*d,-Q(669,1000),
              -Q(1344,1000),-Q(15,1000)*d,-Q(745,1000)]
    require(all(x<=y for x,y in zip(terms,bounds)))
    variance = 2*l+3*r+max((r-s)*d,m+3*s,3*(s-1))/2
    require(variance <= -Q(35,1000)*d)
    require(2*l+3*r+Q(1,2)*(m+3*s)<0 and 2*l-Q(3,8)<0)
    # A conservative shell TV exponent, allowing the square-root losses.
    c0 = min(-max(terms)/2,l*d,(Q(3,8)-2*l)/2)/2
    theta = min(Q(1,8),c0/4)
    for j in (1,10,100,300,499):
        a = Q(j,1000)
        lstar = min(l/2,a*theta/4)
        require(0<lstar<l and lstar-a*theta<0 and -c0+3*theta/2<0)

print("1,000 window budgets and 5,000 shell choices passed in exact arithmetic.")
# Laurent polynomial identities for a mixed lattice difference and the centered
# slope increment, independent of dimension and of the Ising state.
def mul(a,b):
    c={}
    for (i,j),(k,l) in product(a,b):
        pos=(i+k,j+l)
        c[pos]=c.get(pos,0)+a[i,j]*b[k,l]
    return {p:q for p,q in c.items() if q}
D={(1,0):1,(0,1):-1}
require(mul({(-1,-1):1},mul(D,D))=={(1,-1):1,(-1,1):1,(0,0):-2})
require(mul({(1,0):1,(-1,0):-1},{(1,0):1,(-1,0):1,(0,0):-2})
        =={(2,0):1,(-2,0):-1,(1,0):-2,(-1,0):2})
print("Both lattice shift identities in Appendix A passed.")
