"""Test diagonal conditioning via finite skew cycles. This is outside the DLR model."""
from math import pi,cos,fsum,sqrt
from itertools import product

for p in (11,29,61):
    # Orbit of (x,y) in the integer torus modulo p with increment one.
    def means(x,y):
        return [(cos(2*pi*((x+i)%p)/p)+cos(2*pi*((y+i*x+i*(i-1)//2)%p)/p))/2 for i in range(p)]
    # Average over all starting y and time translations. For equal base
    # increments, sharing x leaves a coherent relative phase.
    def corr(dx,dy):
        return fsum(a*b for y in range(p) for a,b in zip(means(0,y),means(dx,y+dy)))/(p*p)
    err=0
    for dx in (0,1,2):
        for dy in range(p):
            err=max(err,abs(corr(dx,dy)-(cos(2*pi*dx/p)+(dx==0)*cos(2*pi*dy/p))/8))
    vals=[corr(0,y) for y in range(p)]
    mean=fsum(vals)/p
    var=fsum((u-mean)**2 for u in vals)/p
    assert err<1e-12 and abs(mean-1/8)<1e-12 and abs(var-1/128)<1e-12
    print("Cycle",p,"conditional mean and variance",round(mean,7),round(var,7))
# The derivative of a tilted expectation is a covariance.
values=[-1,1,1,-1,1]
obs=[-1,-1,1,1,1]
from math import exp
def F(t):
    w=[exp(t*u) for u in values]
    return fsum(a*b for a,b in zip(w,obs))/fsum(w)
d=fsum(a*b for a,b in zip(values,obs))/5-fsum(values)*fsum(obs)/25
h=1e-5
assert abs((F(h)-F(-h))/(2*h)-d)<1e-8
# Hidden common mixing of two laws violates the r=1 prediction.
from fractions import Fraction as Q
p,q=Q(1,5),Q(4,5)
diff=(p*p+q*q)/2-((p+q)/2)**2
assert diff==Q(9,100)
print("Shared-mixture defect in a one-replica prediction",diff)
# Finite-rank block means whose off-diagonal Gram floor would be
# incorrectly exceeded if the diagonal reserve alone were used.
for n in (2,4,8,16,32,64):
    inner=Q(1,5)
    cross=Q(1,4)
    signed=2*n*(1+(n-1)*inner-n*cross)
    assert (signed>=0)==(n<=16)
print("Gram sign control passes at 16, fails at 32")
