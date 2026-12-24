"""Exact Laplace moment test and sampled positive correction checks."""
from fractions import Fraction as F
from math import sin, pi
import json
def average(n):
    # Constant Fourier coefficient of the Fejer square.
    return 1+2*sum((1-F(k,n))**2 for k in range(1,n))
def fejer(n,u):
    if abs(sin(u/2))<1e-13:
        return n
    return (sin(n*u/2)/sin(u/2))**2/n
def bound(n,u):
    return (fejer(n,u)+(fejer(n,u+pi/n)+fejer(n,u-pi/n))/2)/n
ns = (2,3,7,16,31,64)
for n in ns:
    assert average(n)==F(2*n*n+1,3*n)
    for j in range(5001):
        u=pi*j/5000
        assert 4/pi**2/(1+n*u)**2 - 1e-12 <= bound(n,u) <= 2+1e-12
c2,c0 = F(9,32),F(9,16)
k2,k0 = (4*c/120 for c in (c2,c0))
assert (k2,k0)==(F(3,320),F(3,160))
# Model moments by four integrations by parts, b=1 and factor of pi restored.
for k in range(201):
    for c,ka in ((c2,k2),(c0,k0)):
        value=F(1,k+1)
        for j in range(1,5):
            value*=F(j,k+1)
        assert 5*ka*value == 4*c/(k+1)**5
p,q=[1],[-1,2]
for k in range(2,129):
    y=[0]*(k+1)
    for i,a in enumerate(q):
        y[i]-=2*a
        y[i+1]+=4*a
    for i,a in enumerate(p):
        y[i]-=a
    assert sum(map(abs,y)) <= 7**k
    p,q=q,y
print(json.dumps(dict(grid_only=5001*len(ns),moments=402,degree_checked=128,kappa_times_pi_b2=[str(k2),str(k0)]),sort_keys=True))
