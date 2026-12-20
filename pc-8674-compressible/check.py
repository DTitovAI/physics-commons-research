"""Exact discrete tests and floating-point stress cases for PC-8674."""
from math import isqrt, pi, sin, asin, acos, sqrt, dist
from itertools import combinations
from random import Random
assert __debug__

def c(n):
    return 1 + isqrt(12*n-4)

def target(n):
    return 3*n-c(n)

dirs = ((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
S = {(0,0)}
e = 0
for j in range(1,201):
    x,y = j,0
    for dx,dy in dirs[2:]+dirs[:2]:
        for _ in range(j):
            x,y = x+dx,y+dy
            assert (x,y) not in S
            e += sum((x+i,y+k) in S for i,k in dirs)
            S.add((x,y))
            assert e == target(len(S))
    assert (x,y)==(j,0)
    assert len(S)==1+3*j*(j+1)
print("exact shell prefixes through",len(S),"edges",e)
for n in range(3,100001):
    assert c(n)<=n+3
    assert c(n)-c(n-1)<=1
    b=c(n)-4
    if b>=3:
        assert c(n-b)>=c(n)-6
for i in range(2,502):
    for j in range(2,502):
        assert target(i)+target(j)<target(i+j-1)
print("rounding through 100000 and 250000 articulation tests passed")

alpha,beta=19/20,21/20
theta0=2*asin(alpha/(2*beta))
K=6*beta/(pi*alpha**2*sin(theta0))
assert theta0>2*pi/7 and K<3
def penalty(sides):
    s=0.
    for a,b,d in ((0,1,2),(2,0,1),(1,2,0)):
        x,y,z=sides[a],sides[b],sides[d]
        theta=acos((y*y+z*z-x*x)/(2*y*z))
        s+=max(0.,1-3*theta/pi)
    return s
# A deficit occurs even with zero distortion on both incident edges.
assert penalty([alpha,1.,1.])>0
for i in range(21):
    for j in range(21):
        for k in range(21):
            sides=[alpha+t/200 for t in (i,j,k)]
            assert penalty(sides)<=K/2*sum(abs(t-1) for t in sides)+1e-12
print("9261 length triples and opposite-edge example passed")
rng=Random(8674)
base=[(u+v/2,v*sqrt(3)/2) for u,v in ((0,0),)+dirs]
runs=0
for mask in range(1,128):
    for rep in range(20):
        p=[(x+rng.uniform(-.015,.015), y+rng.uniform(-.015,.015)) if rep else (x,y)
           for i,(x,y) in enumerate(base) if (1<<i)&mask]
        pairs={(i,j):dist(p[i],p[j]) for i,j in combinations(range(len(p)),2)}
        assert all(v>=alpha for v in pairs.values())
        edges={a:v for a,v in pairs.items() if v<=beta}
        dev=sum(abs(x-1) for x in edges.values())
        d=sum(penalty([edges[w] for w in combinations(t,2)])
              for t in combinations(range(len(p)),3)
              if all(w in edges for w in combinations(t,2)))
        assert d<=K*dev+1e-11 and len(edges)-d<=target(len(p))+1e-11
        assert -2*len(edges)+6*dev>=-2*target(len(p))+2*(3-K)*dev-1e-11
        runs+=1
print("seven-site subsets including distortions",runs,"passed")
