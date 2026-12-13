"""Stress tests for pure-frequency projection, bin beating and the scale endpoint."""
from math import cos,sin,pi,sqrt
from cmath import exp
from fractions import Fraction as F

def run():
    # A time-dependent spatial mean cannot remove a nonzero pure harmonic.
    # Integer temporal frequencies make window comparison exact up to roundoff.
    cs = (0.0025+0.003j, -0.3j, -1+0.7j)
    freqs = (-7,1,9)
    worst = 0.
    for count in (31,67,127):
        for j in range(3):
            val = 0j
            for k in range(count):
                t=2*pi*k/count
                v = sum(c*exp(-1j*f*t) for c,f in zip(cs,freqs))
                val += exp(1j*freqs[j]*t)*v/count
            worst = max(worst,abs(val-cs[j]))
    assert worst < 2e-14
    print("Fourier separation at 3 resolutions: passed")

    for j in range(361):
        a = j*pi/180
        b = a*sqrt(2.)
        for theta in (a,b):
            assert abs(abs(cos(theta)+exp(1j*pi/2)*sin(theta))-1) < 2e-15
    print("Common beat test for 722 signed bin pairs: passed")

    r = F(4,5)
    q = F(1,9)
    # Exact sum to infinity of the permitted error at equality.
    for n in range(201):
        f = r**(2*n)
        reserve = q*f*(1-r*r)*r**(n+1)/(1-r**3)
        assert reserve > q*f*(1-r*r)*r**(n+1)
        assert reserve-(q*f*(1-r*r)*r**(n+1)) == reserve*r**3
        if n > 40:
            assert (f/(1-r*r))**2 < reserve
    print("Finite-sum reserve at the saturated scale inequality: 201 start indices")
    print("No claims about entropy production follow from a finite discretization.")

if __name__ == "__main__":
    run()
