"""Construct the two event measurements and calculate their three mean errors."""
from itertools import product
from math import sqrt, isclose
from fractions import Fraction as Q
assert __debug__
def dot(v,w):
    return sum(a*b for a,b in zip(v,w))
def sq(v):
    return dot(v,v)
def near(a,b):
    assert isclose(a,b,rel_tol=1e-11,abs_tol=5e-14),(a,b)
def instance(x,r,c):
    # Readouts are zero. Each Q projection keeps a separate plane.
    psi=[sqrt(1-x),0,sqrt(x),0]
    v=[s*t for s in (sqrt(1-r),sqrt(r)) for t in (c,sqrt(1-c*c))]
    diff=[a-b for a,b in zip(psi,v)]
    p1=[u*dot(diff,psi)/sq(diff) for u in diff] if sq(diff)>0 else [0.]*4
    p0=[a-b for a,b in zip(psi,p1)]
    near(dot(p0,p1),0)
    near(sq(p0)+sq(p1),1)
    for a,b,d in zip(p0,p1,v):
        near(a-b,d)
    A=sqrt(x*r)+sqrt((1-x)*(1-r))
    p=sq(p1)
    q=sq(p0[2:])+sq(p1[2:])
    near(p,(1-c*A)/2)
    near(sq(psi[2:]),x)
    near(q,(x+r)/2)
    if x==0 and c in (-1,1):
        near(q,2*p*(1-p))
    return p,q
grid=[i/8 for i in range(9)]
for x,r,c in product(grid,grid,[-1,-.6,0,.35,1]):
    instance(x,r,c)
p,q=instance(0,9/25,1)
near(p,.1)
near(q,.18)
assert (1-2*Q(1,10))**2==1-2*Q(9,50)
assert (1-2*Q(1,10))**2>1-2*Q(1,5)
print("405 reflection tests passed. At p=1/10, x=0 the endpoint 9/50 is attained. 1/5 fails the exact test.")
