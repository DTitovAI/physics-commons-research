"""Finite model of the BV pairing estimate. Frequencies here are deliberately moderate."""
from fractions import Fraction as F
assert __debug__
def w(t):
    return abs(4*(t%1)-2)-1
def mask(t):
    t %= 1
    return max(0,min(1,8*t,3-8*t))
for j in range(1,7):
    K=64*j
    points=[F(i,8*K) for i in range(8*K)]
    for i in (0,1):
        shift=F(i,2)
        top=[x for x in points if F(1,8)<=(j*x-shift)%1<F(1,4)]
        assert len(top)*8==len(points)
        b=lambda x: w((j+1)*x)+2*(x>F(2,5))
        bvtest=sum(b(x)*w(K*x) for x in top)/(8*K)
        assert abs(bvtest)<=F(4*(j+1)+2,K)
        energy=sum(mask(j*x-shift)*w(K*x)**2 for x in top)/(8*K)
        assert energy==F(3,64) # grid mean of w^2 is 3/8 vs continuum 1/3
print("12 plateau tests passed on periodic grids, including a discontinuous BV reference")
