"""Checks of scalar estimates and a flat zero-free disk. No surface theorem by computation."""
from math import pi, exp, log, fsum, isclose
from cmath import rect
from random import Random
random = Random(732)
if not __debug__:
    raise RuntimeError('requires assertions')
# Check the log loss, circular mean and contraction independently of the surface.
unit = [rect(1., 2*pi*j/4096) for j in range(4096)]
tested = 0
for z in [0, 1, 4/3, 2, 4, -3, 2j]+[
        rect(10**random.uniform(-5, 4), random.uniform(-pi, pi)) for _ in range(120)]:
    s, t = abs(1.-z/2), abs(z)/4
    assert max(s,t) >= 1/3-1e-14
    assert log(max(s,t)) >= -1.2*min(1.,abs(z))-1e-14
    if min(s,t) < .99*max(s,t):
        avg = fsum(log(abs(1.-(.5+e/4)*z)) for e in unit)/len(unit)
        assert abs(avg-log(max(s,t))) < 1e-11
        tested += 1
for e in unit:
    a = .5+e/4
    assert abs(1.-a) <= .75+1e-14
    for xi in [0., .01, .25, .7, .9, 1.]:
        assert abs(1.-xi*a) <= 1.+1e-14
print('Circular means away from ties:',tested,'| contraction phases:',len(unit))
# Exact expression for the weighted R-integral of one atom at distance r.
# Check both sides of r=5 including the junction. C_alpha=3/alpha.
count = 0
for alpha in [.01, .3, 1., 2.]:
    for delta in [alpha*.01, alpha*.2, alpha*.49]:
        for r in [0., 4.999, 5., 5.001, 8., 19., 100.]:
            tail = exp(-delta*max(5.,r))
            if r<5:
                ann = exp(-5*delta-alpha*(5-r))/(alpha+delta)
            else:
                ann = (exp(-delta*r)-exp(-5*delta-alpha*(r-5)))/(alpha-delta)
                ann += exp(-delta*r)/(alpha+delta)
            assert 0<ann<=3*tail/alpha
            count += 1
print('Weighted annular kernel tests:', count)
# Analytic model log|s| = C - pi*r^2/2, Laplacian -2*pi.
# Test against (1-(r/R)^2)^3 on r<R, zero outside. With t=(r/R)^2,
# Laplacian of the bump equals 4*(-3+12*t-9*t*t)/R^2.
def integ(poly):
    return fsum(a/(i+1) for i,a in enumerate(poly))
for C in [-3.,0.,13.]:
    for R in [.5,1.,11.,120.]:
        H = -pi*R**2/2
        lhs = 4*pi*integ([-3*C,12*C-3*H,-9*C+12*H,-9*H])
        rhs = -2*pi*pi*R**2/4
        assert isclose(lhs,rhs,rel_tol=1.e-11,abs_tol=1.e-11)
print('PASS radial Poisson bump identity at 12 parameter pairs and scalar estimates.')
