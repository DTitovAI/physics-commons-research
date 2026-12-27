"""Numerical diagnostics of the exact massive oscillator, independent of the jet recursion."""
from math import sqrt, cos, sin, pi

assert __debug__
# Scalar forcing 1 + t + t^2, zero data. Leading position at the first
# fast half period is 2*ell^2 for any fixed spatial frequency.
for k in (0, 2, 20):
    errors=[]
    for n in (8, 12, 16, 20):
        ell=2.0**(-n)
        A=sqrt(k*k+ell**(-2))
        t=pi*ell
        val=((1+t+t*t)-2/A**2-(1-2/A**2)*cos(A*t)-sin(A*t)/A)/A**2
        # Evaluate the retarded integral as a separate check.
        N=512
        f=lambda r: sin(A*(t-r))*(1+r+r*r)/A
        quad=(f(0)+f(t)+sum((4 if i%2 else 2)*f(i*t/N) for i in range(1,N)))*t/(3*N)
        assert abs(quad-val) < 5e-10*ell**2
        errors.append(abs(val/ell**2-2))
    assert errors[-1] < 4e-6
    print("k",k,"normalized half-period deviations",*(format(x,'.3e') for x in errors))
# The naive uniform O(ell^2) estimate on undifferentiated bounded forcing
# fails at resonance. Choose A = 2 pi n and k=0, forcing sin(A t).
for n in (10, 100, 1000):
    A=2*pi*n
    r=sin(A)/(2*A*A)-cos(A)/(2*A)
    assert abs(A*abs(r)-.5)<1e-10
print("Resonance control: bounded forcing alone gives first order at t=1")
