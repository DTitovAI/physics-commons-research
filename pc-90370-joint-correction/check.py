"""Rational supporting-plane certificate with no scientific packages.
Python 3.9+, run with assertions enabled. No integration from trajectories.
"""
from fractions import Fraction as F
from math import isqrt
if not __debug__: raise RuntimeError("Enable assertions")
k=F(3,20)
a=F(70710678,10**8)
assert 2*a*a<1
# Uniform margin on the R coefficient using t^2 sqrt(1-t^2) <= 77/200.
assert F(77,200)**2>F(4,27)
assert 2*a*a*(1-F(409,800)*F(77,200))**2>F(4,5)**2
def floor_sqrt(x):
    D=10**9
    v=F(isqrt((x.numerator*D*D)//x.denominator),D)
    assert v*v<=x<(v+F(1,D))**2
    return v
def tangent(Z,d):
    # Bound the factor in front of t*sqrt(1-t*t).
    C=(Z-1+d*d)/(2*d)
    assert C>=0 and d>=k and k*(1+d*d)/(2*d)<=F(409,800)
    def at(m):
        v=F(m,2**28)
        t=2*v/(1+v*v)
        r=(1-v*v)/(1+v*v)
        assert t*t+r*r==1 and r>0 and t>0
        y=a*(1/t+Z*t/2-k*C*t*r)+k*(3*t*t/2-1)
        slope=a*(-1/(t*t)+Z/2-k*C*(1-2*t*t)/r)+3*k*t
        return slope,min(y-slope*t,y+slope*(1-t))
    # Point selection only. The final rational tangent suffices on its own.
    l,h=0,2**28
    while l+1<h:
        m=(l+h)//2
        if at(m)[0]<0:l=m
        else:h=m
    return at(l)[1]
def certificate(N):
    Q=[1-F(j,N)**4 for j in range(N,-1,-1)]
    vals=[]
    for q in Q[:-1]:
        Z=min(F(101),floor_sqrt(1/(1-q*q)))
        assert 1<=Z and Z*Z*(1-q*q)<=1
        d=min(F(13,2),max(k,floor_sqrt(Z-1)))
        val=tangent(Z,d)
        H=F((val*10**8).__floor__(),10**8)
        assert F(113,100)<H<=val
        vals.append(H)
    bound=2*sum(v*(r-l) for v,l,r in zip(vals,Q,Q[1:]))
    print('cells',N,'min slope',min(vals),'2 integral',bound,'=',float(bound))
    return bound
if __name__=='__main__':
    for N in [256,1024,4096]:
        bound=certificate(N)
    assert bound>F(252512,100000)
