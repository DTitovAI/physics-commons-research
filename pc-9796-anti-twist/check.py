"""Exact polynomial checks, rearrangement tests and spherical integration."""
from fractions import Fraction as Q
from itertools import product
import numpy as np

# Sparse polynomials in the three space coordinates.
zero = (0,0,0)
def add(*args):
    z = {}
    for a in args:
        for k,v in a.items():
            z[k] = z.get(k,0) + v
    return {k:v for k,v in z.items() if v}

def scale(c,a):
    return add({k:c*v for k,v in a.items()})

def mul(a,b):
    return add(*({tuple(x+y for x,y in zip(i,j)):v*w}
                  for i,v in a.items() for j,w in b.items()))

def d(i,a):
    return {k[:i]+(k[i]-1,)+k[i+1:]:k[i]*v for k,v in a.items() if k[i]}

def lap(a):
    return add(*(d(i,d(i,a)) for i in range(3)))

def adv(v,a):
    return add(*(mul(v[i],d(i,a)) for i in range(3)))

def curl(v):
    return [add(d(i,v[j]),scale(-1,d(j,v[i]))) for i,j in [(1,2),(2,0),(0,1)]]

def twist(v):
    return d(2,curl(v)[2])

one = {zero:Q(1)}
x,y,z = [{k:Q(1)} for k in [(1,0,0),(0,1,0),(0,0,1)]]
z2 = mul(z,z)
def example(b,c,l,s,nu):
    f = add(one,scale(-1/(2*l*l),z2))
    u = [add(scale(-s/2,x),scale(-c,mul(y,f))),
         add(scale(-s/2,y),scale(b,mul(x,f))),scale(s,z)]
    assert not add(*(d(i,v) for i,v in enumerate(u)))
    w = curl(u)
    assert not twist(w)
    # No use of the pressure equation in this computation.
    wt = [add(adv(w,v),scale(-1,adv(u,t)),scale(nu,lap(t))) for v,t in zip(u,w)]
    assert [p.get(zero,0) for p in wt] == [0,0,(b+c)*(s-nu/l**2)]
    assert twist(wt) == add(scale(-4*b*c/l**2,one),scale(6*b*c/l**4,z2))
    if b==c:
        assert not add(mul(x,w[1]),scale(-1,mul(y,w[0])))

for pars in product([2,3],[1,2],[1,7],[0,2],[0,Q(3,4)]):
    example(*map(Q,pars))
print("32 initial velocities/viscosities: exact vorticity equation, tilt and determinant test agree")

# Direct Biot-Savart integration for h=r^(2k). Integrate the prescribed
# swirl in cylindrical coordinates first, then sample the original kernel.
from math import comb
nodes,weights = np.polynomial.legendre.leggauss(32)
for R,k in product([0.4,1.0,1.8],range(7)):
    r,t = R*(1+nodes[:,None])/2, nodes[None,:]
    rh2,zv = r*r*(1-t*t),r*t
    rhw = sum(comb(k,j)*rh2**(j+1)*zv**(2*(k-j)+1) /
              ((2*j+2)*(2*(k-j)+1)) for j in range(k+1))
    direct = 3*R/4 * (weights @ (rhw*zv/r**3) @ weights)
    factor = Q(1,2*k+2)-Q(3,2*(2*k+3))+Q(1,2*(2*k+5))
    if not k:
        assert factor == Q(1,10)
    assert abs(direct-float(factor)*R**(2*k+2)) < 2e-12*max(1,abs(direct))
print("21 radial monomials/cutoffs: original kernel matches potential integration")

def F(r):
    r = min(Q(1),r)
    return 5*r**2-5*r**3+r**5

assert 1-F(Q(1,4)) == Q(783,1024)
from itertools import combinations
n = 10
for R in (Q(2,7),Q(1),Q(9,5)):
    r = [Q(i,n) for i in range(n+1)]
    m = [F(t/R)-F(s/R) for s,t in zip(r,r[1:])]
    for k in range(n+1):
        worst = F(r[k]/R)
        for I in combinations(range(n),k):
            if sum((r[i+1]**3-r[i]**3 for i in I),Q(0)) <= r[k]**3:
                assert sum((m[i] for i in I),Q(0)) <= worst
    # Check all subsets for each central volume budget.
    for mask in range(1<<n):
        holes = [i for i in range(n) if mask>>i&1]
        volume = sum((r[i+1]**3-r[i]**3 for i in holes),Q(0))
        budget = next(t for t in r if t**3 >= volume)
        assert sum((m[i] for i in holes),Q(0)) <= F(budget/R)
print("3072 concentric exception patterns: extremal mass and cutoff truncation verified")
print("All checks passed.")
