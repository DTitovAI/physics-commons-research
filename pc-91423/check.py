"""Exact scalar margins and rational finite-grid tests of the dual functions."""
from fractions import Fraction as F
from math import sqrt

lo,hi=F(70710678,10**8),F(70710679,10**8)
assert 2*lo**2<1<2*hi**2
b=1-hi
eps=F(2,25)
assert lo*eps*(b-eps)>(1-lo)/3-F(3,2)+2*hi
assert b/2-eps/2>(1-lo)/3
assert b**2/(1+hi)+b/2>2*(1-lo)/3
assert 2*(1-lo)<lo
assert lo/4>(1-lo)/3
assert (b-eps)**2-(eps**2)/3>0
assert b**2-eps**2/3-hi*eps>0
print('Rational bounds on all scalar margins passed')

def psi(y,z):
    return -abs(y-z)
def h(y,z):
    return 2*max(0,rho-max(y,z))
def g(y,z):
    return max(0,min(max(y,z)-rho,rho-min(y,z)))
def W(y,z):
    return h(y,z)+g(y,z)
def clip(y,z):
    return -max(abs(y-z),2*left-y-z,y+z-2*right)
def second(x,y):
    half=max(0,H-y)
    return x-H-max(-half,min(half,2*max(0,x-start)-H))

for n in (40,80,160):
    # All distances represented as integer multiples of 1/n.
    rho=n//5
    left,right=n//4,3*n//4
    H,start=n//8,n//4
    for f in (lambda y,z:psi(y,z)-h(y,z),lambda y,z:psi(y,z)+g(y,z),clip,second):
        assert all(abs(f(i,j)-f(i+1,j))<=1 and abs(f(i,j)-f(i,j+1))<=1
                   for i in range(n) for j in range(n))
    a=7*n//10
    # Midpoint quadrature on short edges. W is evaluated at twice the coordinates.
    rho*=2
    def edge(i):
        return sum(W(2*i,2*j+1) for j in range(a))
    assert sum(h(0,2*j+1) for j in range(a))==2*edge(a)
    assert edge(0)>2*edge(a) and edge(a)>0
    print('Dual grid checks passed for',n,'subdivisions')
a=sqrt(.5)
print('Prior lower, strict new lower, retained upper: %.10f %.10f %.10f'%
      (1+a/4,1+2*(1-a)/3,2-a))
