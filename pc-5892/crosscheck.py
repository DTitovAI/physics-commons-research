"""Quantitative cross-checks. These do not integrate the fluid equations."""
from fractions import Fraction as Q
from math import log, pi


# powers of h
q=Q(3,4)
b=Q(5,4)
assert 1<b<2*q and q<1
assert q/b==Q(3,5)
assert (Q(-1)+13)/2==6
print("Energy and travel powers:", 2*q-b, 1-q)
print("Log correction per p:",-q/b)
for j in range(1,13):
    h=10.0**(-j)
    cost=h**(-1.25)
    if j>1:
        assert cost*h>last
    last=cost*h
    # p=3 example in log variables
    assert abs((4*cost+2.25*log(h))-(4*cost-1.8*log(cost))) < 1e-12*cost
print("Growth and log-scale dominance checked at 12 h values.")
# A nonaxisymmetric harmonic against a compact swirl test.
# Integrate angular Fourier terms numerically on a grid.
from cmath import exp
for n in range(1,9):
    for r in (0.23,0.52,0.87):
        assert r**n <= exp(-(1-r)*n).real
        for m in (-n,n,0):
            ave=sum(r**n*exp(2j*pi*(m-n)*j/64) for j in range(64))/64
            assert abs(ave-(r**n if n==m else 0))<1e-12
print("Disk harmonic weight and Fourier selection: OK")
