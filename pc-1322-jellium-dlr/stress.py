"""Continuum multiplier checks and finite-size traps for the voltage argument."""
from math import cos, sin, pi, fsum
def chi(t):
    if t<=1:
        return 1
    x=t-1
    return 1+x**3*(-10+15*x-6*x*x)
def derivative(t):
    if t<=1:
        return 0
    x=t-1
    return -30*x*x*(1-x)**2
def quad(f,n=8192):
    return fsum((1 if j in (0,n) else 2 if j%2==0 else 4)*f(2*j/n)
                for j in range(n+1))*2/(3*n)
maxdiff=0
for z in (0.1,1,4,7,10,15,20,30,50):
    direct=quad(lambda u: z*chi(u)*sin(z*u))
    byparts=1+quad(lambda u: derivative(u)*cos(z*u))
    maxdiff=max(maxdiff,abs(direct-byparts))
assert maxdiff<1e-9
print("Smooth cutoffs, direct versus Poisson reconstruction",9,"within 1e-9")
# Sharp radial cutoff gives 1-cos(R) for a unit Fourier mode.
sharp=[1-cos(j*pi) for j in range(1,21)]
assert max(sharp)-min(sharp)>1.99
print("Unweighted sharp cutoff on a coherent mode has oscillation %.4f" %
      (max(sharp)-min(sharp)))
def sinc(t):
    return sin(t)/t if t else 1.0
for z in (.01,.1,.4,1.,3.,7.,12.,30.,42.):
    integrated=quad(lambda t:z*z*(t/2)**2*sinc(z*t/2))/2
    assert abs(integrated-(sinc(z)-cos(z)))<1e-9
    assert abs(sinc(z)-cos(z))<=2
print("Ball multipliers checked by radial quadrature",9)
# A single nonzero mode gives no positive liminf.
assert all(abs(sinc((n+.5)*pi)-cos((n+.5)*pi)) < .004 for n in range(100,125))
print("Single-frequency small normalized amplitudes",25)
