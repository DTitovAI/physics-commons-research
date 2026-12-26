"""Finite exact tests for PC-14854. No numerical root approximation."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement as multisets
from math import comb

def coefficients(shifts):
    v = [Q(1)]
    for a in shifts:
        v = [x*a + y for x,y in zip(v+[0], [0]+v)]
    return v

def moment(k):
    if k%2:
        return Q(0)
    n = k//2
    return Q(comb(2*n,n), (n+1)*4**n)

def means(shifts):
    b = coefficients(shifts)
    def integral(k):
        return sum(v*moment(k+j) for j,v in enumerate(b))
    z = integral(0)
    p,q,u = (integral(k)/z for k in (1,2,3))
    return p,(4*q-1)/3,2*u-p

def by_harmonics(shifts):
    # In the U basis multiplication by x sends U_j to (U_{j+1}+U_{j-1})/2.
    c=[Q(1)]
    for a in shifts:
        y=[Q(0)]*(len(c)+1)
        for j,b in enumerate(c):
            y[j]+=a*b
            y[j+1]+=b/2
            if j:
                y[j-1]+=b/2
        c=y
    return tuple(c[i]/((i+1)*c[0]) for i in (1,2,3))

vals=(Q(1),Q(1001,1000),Q(2),Q(7),Q(200))
cubics=list(multisets(vals,3))
others=list(multisets(vals,4))+cubics
for d in (5,7,10,19,30):
    others.extend([(x,)*d for x in vals])
    others.append(tuple(vals[i%len(vals)] for i in range(d)))
checks=0
for B in others:
    p,s,r=means(B)
    assert (p,s,r)==by_harmonics(B)
    assert p>s>r>0 and (3+s)*p*p>4*s and s*s>p*r
    for a,b,c in cubics:
        X,Y,Z=a+b+c,a*b+a*c+b*c,a*b*c
        A=r
        H=s*X
        I=p*Y+(p-r)/2
        J=Z+(1-s)*X/4
        disc=18*A*H*I*J-4*H**3*J+H**2*I**2-4*A*I**3-27*A**2*J**2
        assert disc>0 and J-I+H-A>0
        for h in (a,b):
            assert (s/p**2-1)*h**2+(1-s)/4 < 0
        checks+=1
print(len(others),"second factors, moments cross-checked in two bases")
print(checks,"strict cubic discriminants and endpoint checks")
print("includes (u+1)(u+2)^2 on both sides:",(1,2,2) in cubics)
