"""Regression tests for the kernel, cut signs and dyadic estimate (standard library)."""
from fractions import Fraction as F
from math import pi,cos,fsum

def angular(r,s,N=4096):
    return fsum((r*r+s*s-2*r*s*cos(2*pi*j/N))**(-2.5) for j in range(N))/N

def series(r,s,N=180):
    if s>r:r,s=s,r
    v=1./r**5
    a=[v]
    for n in range(1,N):
        v*=((n+1.5)*s/(n*r))**2
        a.append(v)
    return fsum(a)

err=0
for i in range(1,17):
    r=2+i/16
    ss=[j/10 for j in range(1,18)]
    ratios=[]
    for s in ss:
        v=angular(r,s)
        err=max(err,abs(v-series(r,s))/v)
        ratios.append(series(r,s)/series(2,s))
    assert all(x>y for x,y in zip(ratios,ratios[1:]))
    # Negative source at 0.5 and positive source at 1.5, cancel at c=2.
    weight=series(2,.5)/series(2,1.5)
    assert weight*series(r,1.5)<series(r,.5)
assert err<2e-12
print("angular comparisons: 272; maximum relative difference below 2e-12")
print("strict ratio steps: 256; signed cancellation controls: 16")

# Independent check on pairs of interactions from both sides, in log coordinates.
for lo in (.1,.4,.8):
    for hi in (4.,5.,10.):
        a=[series(1.5*2**(j/64),lo)+series(1.5*2**(j/64),hi) for j in range(65)]
        assert all(x+z>2*y for x,y,z in zip(a,a[1:],a[2:]))
print("log-radius midpoint checks: 567")

# A shell starting at distance 2*h_i costs O(h_i^(-4) A_x(4*h_i)).
# With A_x(8*h0) scaled to one, (12) gives the following summable envelope.
def cost(i):return F(2**(4*i),2**(6*max(0,i-2)))
assert [cost(i) for i in range(5)]==[1,16,256,64,16]
assert all(cost(i+1)==cost(i)/4 for i in range(2,100))
total=cost(0)+cost(1)+F(4,3)*cost(2)
print("dimensionless dyadic envelope including initial lag:",total)
assert total==F(1075,3)
# The exponent four alone would give a nonsummable series.
assert len(set(F(2**(4*i),2**(4*max(0,i-2))) for i in range(2,60)))==1

# Point test of the tangent normalization. V=1 on the complement of the
# unit disk centered at the observation point, zero inside.
# (9/(2*pi))*(2*pi)*integral_1^inf r^-4 dr = 3.
assert 9*F(1,3)==3
print("tangent normalization: 3; no conclusion on endpoint exclusion")
