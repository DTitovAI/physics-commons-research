"""Exact finite orientation experiment on two triangles, no continuum inference."""
from fractions import Fraction as F
from math import isqrt

def sqrt_interval(u):
    scale=10**36
    lo=isqrt((u.numerator*scale**2)//u.denominator)
    assert lo**2<=u*scale**2<(lo+1)**2
    return F(lo,scale),F(lo+1,scale)

def pair_energy(x):
    # Kinetic at each fragment = I - projection onto the constant vector.
    # In the simultaneous-permutation invariant sector, basis is 1 and sqrt(2) M.
    # M is the rank-two planar dipole kernel with entries 1 and -1/2.
    # Diagonal terms 0, 2+x/2. Off-diagonal x/sqrt(2).
    a=2+x/2
    l,u=sqrt_interval(a*a+2*x*x)
    return (a-u)/2,(a-l)/2

m=[[F(1) if i==j else F(-1,2) for j in range(3)] for i in range(3)]
assert not any(sum(r) for r in m)
mean=lambda k:sum(x**k for r in m for x in r)/9
assert mean(2)==F(1,2) and mean(3)==F(1,4)
assert mean(3)/4==F(1,16)
print('finite cubic moment and energy coefficient',mean(3),mean(3)/4)
for k in [8,32,128,512]:
    for sign in [-1,1]:
        step=F(1,5*k)
        low=high=0
        for i,a in enumerate([-1,3,-3,1],1):
            l,h=pair_energy(sign*i*step)
            low+=a*(l if a>0 else h)
            high+=a*(h if a>0 else l)
        assert low<=high and (high<0 if sign==-1 else low>0)
        ratio=low/(6*step**3)
        assert abs(ratio-sign*F(1,16))<F(1,k)
        print(k,sign,'scaled difference',round(float(ratio),9))
print('eight strict interval signs certified')
