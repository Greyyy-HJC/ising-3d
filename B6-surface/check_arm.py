"""Finite identities for arm.md and multiples.md. Standard Python only."""
from itertools import product
from math import comb


def verify(ok, label):
    if not ok:
        raise ArithmeticError(label)


def bitdot(i, j):
    return (i&j).bit_count() % 2


def q(i):
    return int(i == 3)


def swap(i):
    return (i%2)*2+i//2


def sgn(i):
    return (-1)**(i%2)


def walsh():
    F=range(4)
    Z=range(2)
    O = [[sgn(q(i)+bitdot(i,p)) for p in F] for i in F]  # twice O in the paper
    for i,j in product(F,repeat=2):
        verify(sum(O[i][p]*O[j][p] for p in F)==4*(i==j),'orthogonality')
    verify(sum(O[0][p]*O[1][p]*O[2][p]*O[3][p] for p in F)==-4,'four equal')
    count=0
    for a,b,c,d,u,v in product(Z,Z,Z,Z,F,F):
        s=[sgn(a*q(p)+bitdot(u,p)+c) for p in F]
        t=[sgn(b*q(p)+bitdot(v,p)+d) for p in F]
        ell=u^v
        for h,i in product(F,F):
            twice_phi=sum(O[i][p]*s[p]*t[p^h] for p in F)
            exponent=bitdot(v^(b*ell),h)+c+d+q(ell)
            if a==b:
                expect=4*sgn(exponent)*(i==(ell^(b*swap(h))))
            else:
                expect=2*sgn(exponent+bitdot(swap(ell),i)+b*bitdot(i,h))
            verify(twice_phi==expect,'Walsh phases')
            count+=1
    print(f'First and second Walsh branches checked at {count} entries.')


def shell():
    # Verify that the bounded-diameter shell chosen for each mark is inside
    # the anchor cube, and that the dyadic search intervals do not intersect.
    count=0
    for x in product(range(-20,21),repeat=3):
        d=max(1,*map(abs,x))
        center=(x[0]+(-2 if x[0]>0 else 2),x[1],x[2])
        verify(max(map(abs,center))+2<=max(4,d+2)<=4*d,'small shells')
        verify(abs(x[0]-center[0])==2,'mark on shell')
        count+=1
    for k in range(2,17):
        b=128**comb(k,2)*4
        for _ in range(comb(k,2)):
            verify(8*(b//128)<b//8,'scale intervals')
            b//=128
        verify(b==4,'final candidate')
    print(f'Bounded-diameter shell geometry checked at {count} positions.')
    print('Dyadic gap search checked through 16 marks.')


if __name__=='__main__':
    walsh()
    shell()
