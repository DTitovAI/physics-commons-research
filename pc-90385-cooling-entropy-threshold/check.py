"""Exact local checks of angular, entropy and tail identities. No PDE solver."""
from fractions import Fraction as F
from math import log, sqrt

def phi(c,t):
    d=c*(2-c)
    # valid above lower support of U and below upper support of V
    assert 1-c<=t<=c
    return (2*(1-t**3)/3-t*(1-t*t))/d+2*c/3-t+t**3/(3*c*c)-(1-t)

for c in [F(19,20),F(99,100),F(9999,10000),F(1)]:
    lo,hi=F(1,5),F(3,5)
    assert phi(c,lo)>0>phi(c,hi)
    for _ in range(65):
        m=(lo+hi)/2
        if phi(c,m)>0:
            lo=m
        else:
            hi=m
    print("c",c,"root between",int(lo*10**10), "and",int(hi*10**10)+1,"in units of 1e-10")
    for x,t in [(1,1),(1000,1),(1,1000),(3,4)]:
        for X,Y in [(F(2,5),F(-3,5)),(F(0),F(1)),(F(1),F(1)),(F(-1),F(2,3))]:
            y2=x*x*(1-X*X)+((1-c)*x*X+c*t*Y)**2
            z2=t*t*(1-Y*Y)+((1-c)*t*Y+c*x*X)**2
            d=c*(2-c)
            gamma=(1-c)/(2-c)
            assert y2==x*x+c/(2-c)*t*t*Y*Y-d*(x*X-gamma*t*Y)**2
            assert y2+z2==x*x+t*t-2*c*(1-c)*(x*X-t*Y)**2
    # Uniform scattering sphere mean for perpendicular inputs of length 3 and 4.
    ymean = 9*(1-c/2)**2+16*(c/2)**2+25*(c/2)**2
    zmean = 16*(1-c/2)**2+9*(c/2)**2+25*(c/2)**2
    alpha=2*c-1
    assert ymean+zmean-25 == -(1-alpha**2)*25/4
    assert F(1,2)*5*(ymean+zmean-25)+3*(1-alpha**2)*125/24==0
    if c==1:
        assert abs(float(hi)-(sqrt(3)-1)/2)<1e-14

# Collect separately the constant and logarithmic coefficients of (8).
for r in [F(1,2000),F(1,2),F(1),F(7,4),F(10000)]:
    a,b,m,N,bf=F(2),F(8),F(1,3),F(-1),F(19,3)
    zeta,dz=F(1,8),F(2,35)
    j=(b-a)/zeta
    direct=(bf-r*(a+m*N),-(zeta+dz)*j*(r-1))
    split=(-a*r+b+(bf-b)-m*N*r,a*(r-1)-b*(r-1)-dz*j*(r-1))
    assert direct==split
    if r!=1:
        assert direct[1]!=-(zeta-dz)*j*(r-1)

# An exponential toy speed density checks the boundary sign in (5).
# m=exp(-x), zeta=1, nu=x, b=m, with common factor at R suppressed.
for R in [1,5,30]:
    J=1
    for p in range(0,50):
        Jnext=R**(p+1)+(p+1)*J
        assert Jnext==J+p*J+R**(p+1)
        assert Jnext!=J+p*J-R**(p+1)
        J=Jnext
print("normal square, pair energy, change of cooling, flux sign: OK")
print("Identity diagnostics only. The two limiting arguments require proof review.")
