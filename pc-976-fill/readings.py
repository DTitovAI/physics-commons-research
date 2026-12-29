"""Rational controls for an angular block, class infimum and boost threshold."""
from fractions import Fraction as Q
import math

def square(z): return z*z
def th(k): return (3+k*k)/(4*k)
def round_test(k,p):
    # exp(f)=p, R=1. The positive root solves x^2+2*k*cosh(f)*x+k^2-l^2=0.
    c=(p+1/p)/2
    t=(1-k*k)/2
    assert t**2+2*k*c*t+k*k-1 == 2*k*t*(c-th(k))
    for ell in range(1,8):
        det=(-k*p)*(-k/p)-ell**2
        assert det<0
        assert -k*p-k/p==-2*k*c
    # Two independent routes to exact attainment at zero boost.
    u2=Q(1,2)
    v2=u2/k**2
    H=k*(v2-u2)
    assert H==(1-k*k)/(2*k)
    assert H*k==t
    assert H**2==(1-k*k)**2*u2*v2
    assert H**2==((1/k-k)*(k-k**3))*u2*v2
    assert 1-k-t==(1-k)**2/2

if __name__=='__main__':
    for j in range(1,32):
        for p in (Q(1,20),Q(1,4),Q(1),Q(4),Q(20)):
            round_test(Q(j,32),p)
    print("Rational round checks",31*5)
    assert 481 < (17+6)**2
    print("k=1/2 p=4. m5/R =",format((math.sqrt(481)-17)/16,'.12f'),"lower comparator/R = 3/8")
    # Compactly supported radial model with ramps in three disjoint shells.
    # Only the integral of each profile derivative enters.
    # (p0,p1,q0,q1). Integral of p*q' - q*p' on each shell.
    ramp=[(1,1,0,1),(1,0,1,1),(0,0,1,0)]
    assert sum(p0*q1-q0*p1 for p0,p1,q0,q1 in ramp)==2
    print("Separated-output form / (2*pi) = 2")
