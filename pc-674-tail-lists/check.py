"""Checks on finite configurations and constants. No simulated stationary gas."""
from fractions import Fraction as Q
from math import cos,pi,sqrt,ceil
from itertools import product
from collections import Counter


def plus(u,v):
    return tuple(a+b for a,b in zip(u,v))
def scale(c,u):
    return tuple(c*a for a in u)
def minus(u,v):
    return plus(u,scale(-1,v))
def dot(u,v):
    return sum(a*b for a,b in zip(u,v))
def norm(u):
    return dot(u,u)
def unit(t):
    return ((1-t*t)/(1+t*t),2*t/(1+t*t))

grid={unit(Q(a,b)) for a in range(-12,13) for b in range(1,7)}
grid.add((Q(-1),Q(0)))
assert all(norm(v)==1 for v in grid)
frequencies=0
for k in product(range(-6,7),repeat=2):
    counts=Counter(dot(v,k) for v in grid)
    if k==(0,0):
        assert max(counts.values())==len(grid)>2
        continue
    assert max(counts.values())<=2
    frequencies+=1
# A diameter of an annular velocity support need not obey the two-point bound.
assert len({dot((1,0),(0,y)) for y in [1,2,3]})==1
assert 2**2==2*(1**2+1**2) and 3**2>2*(1**2+1**2+1**2)
print("nonzero spectral directions including multiples",frequencies,"circle sample",len(grid))

u=(Q(1),Q(0))
a,b,c,d=Q(1,8),Q(1,4),Q(1,8),Q(3,4)
assert 2*a<1 and b+2*c<d<1-a
geometric=0
for w,T in product(grid,[1,2,9,64]):
    rel=minus(u,w)
    if norm(rel)<1:
        continue
    # z is a rational coefficient along the unnormalized perpendicular.
    perp=(-rel[1],rel[0])
    z=b/3
    for t in (T,Q(3*T,2),2*T):
        y=plus(scale(t,rel),scale(z,perp))
        assert T*T<=norm(y)<=(4*T+b)**2
        assert dot(y,rel)/norm(rel)==t
        witness=plus(y,scale(t,w))
        assert norm(minus(witness,scale(t,u)))<b*b
        v=unit(c/(2*T))
        assert norm(minus(u,v))<=(c/T)**2
        assert norm(minus(witness,scale(t,v)))<d*d
        assert norm(minus(witness,plus((a,0),scale(t,v))))<1
        geometric+=1
print("rational strip and near-tag tests",geometric)

# Independent midpoint quadrature for the angle integral (unit speed).
n=65536
width=4*pi/(3*n)
integral=sum(sqrt(2-2*cos(pi/3+width*(j+0.5))) for j in range(n))*width/(2*pi)
assert abs(integral-2*sqrt(3)/pi)<1e-9
for s in (0.25,1,4):
    for T in (16,256,4096):
        count=ceil(pi*s*T/float(c))
        assert s*pi/count <= float(c)/T
        # (8) at unit intensity differs from (9) by one ceiling error.
        denominator=4*sqrt(3)*float(b)*s*T/pi
        expected=2*count/denominator
        limit=pi*pi/(2*sqrt(3)*float(b*c))
        assert -1e-11 <= expected-limit <= 2/denominator+1e-11
print("angular coefficient and grid ceiling checked")

# Only a finite deleted set gets an escape time. Equal velocities need not exit.
for j in range(1,81):
    w=unit(Q(1,2**j))
    rel=minus(w,u)
    start=(Q(j),Q(-3))
    t=2**j*(j+5)
    assert t*t*norm(rel) > (j+4)**2
    assert norm(start)<(j+3)**2
    assert norm(plus(start,scale(t,rel)))>1
assert norm(plus((a,0),scale(10**100,minus(u,u))))<1
print("unequal-velocity escape examples",80,"equal-velocity control retained")
print("No test of existence, spectral convergence or Palm stationarity.")
