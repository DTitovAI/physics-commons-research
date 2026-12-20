"""Deterministic numerical consistency checks only. No external modules."""
from math import pi,sqrt,asinh,erf,exp,expm1,log,cos,sin,fsum
assert __debug__

# N=1 at the center of the unit square, exponent s=1. Integrating over
# relative coordinates gives the product of two tent weights for the
# background self interaction. Compare the direct polar integral with (2).
def neutral(t):
    one=sqrt(pi)*t*erf(.5/t)
    two=sqrt(pi)*t*erf(1/t)+t*t*expm1(-1/t**2)
    return two**2-2*one**2
h=.001
ts=[exp(h*(i+.5)) for i in range(-26000,26000)]
twice=2/sqrt(pi)*h*fsum(neutral(t)/t for t in ts)
direct=-4*asinh(1)-4*(sqrt(2)-1)/3
assert abs(twice-direct)<1e-9
assert abs(twice/2-direct)>.1
print("single-site neutral energy at s=1 agrees with polar integral within 1e-9")
a2=2/sqrt(3)
def theta(t):
    return fsum(exp(-a2*(i*i+i*j+j*j)/t**2)
                for i in range(-45,46) for j in range(-45,46) if i or j)
for t in (.1,.25,.5,1.,1.5,3.,4.):
    # The unit-area triangular lattice is isometric to its reciprocal.
    assert abs(1+theta(t)-pi*t*t*(1+theta(1/(pi*t))))<2e-12
    d=neutral(t)-theta(t)+pi*t*t
    assert d>=-theta(t)-2*sqrt(pi)*t**3-1e-12
    assert d>=-1-theta(t)+pi*t*t-1e-12
print("Poisson normalization and background inequalities passed at 7 widths")
# Pure geometry. Check the equality constant, a missing direction and
# the cost of dividing the available arc into more than six smaller arcs.
def cap(z):
    return z-sin(z)*cos(z)
R2=a2/3
q=pi/6
assert abs(R2*(pi-6*cap(q))-1)<1e-14
assert .034<R2*(pi-5*cap(q))-1<.036
for k in range(7,1001):
    assert R2*(pi-k*cap(pi/k))>1
for j in range(1,1001):
    z=q*j/1000
    assert cap(z)*q<=cap(q)*z+1e-15
print("six-cap equality and strict geometric controls passed")
for M in (8.,12.,16.,24.,40.,80.,100.,200.,500.):
    rr=a2*(1-3*log(M)/M)
    y=(M+1)/a2
    assert 0<rr<a2
    assert exp(-rr*y)>=exp(-1-M)*M**3*(1-1e-12)
    assert exp(-a2*y)<exp(-1-M)*M**3
print("shrinking scale threshold and full-spacing negative control passed")
