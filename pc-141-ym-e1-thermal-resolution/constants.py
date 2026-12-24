"""Controls for coarse envelopes and the independent angular integral."""
from fractions import Fraction as F
from math import exp, fsum, log, pi, sqrt
from itertools import product
import json

# Conservative rational bounds, pi < 22/7, e < 3.
p = F(22, 7)
assert 8/(3*p**3) > F(1, 16)
assert 4/(3*p*3*20) > F(1, 256)
assert 4*4/p/256**3/1024 > F(1, 2**34)
assert F(16, 3)*4**3*64 < 2**15
assert (1+44*F(49, 20))**2/2 + 27 < 6000
assert F(49, 20)**2 > 6 and 768*44**3 < 2**27
assert (1+F(81, 128)/p**2)**128 > 2*4**4
assert 12*1024+9 < 13000

# Numerical evaluations of the log prefactors after log(2V) <= V.
log_upper = 15*log(2)+3*log(9)+3+3*log(32*20**1.5)
log_lower = 96+3*log(16)+34*log(2)+3+3*log(3)
assert log_upper < 64 and log_lower < 150
for t in range(81):
    end = 32*pi+t/2
    for parity in [0, 1]:
        centers = [2+20*j for j in range(parity, 20, 2) if 3+20*j <= end]
        assert centers[0] <= 42 and end-centers[-1] <= 42
assert 4**4*exp(-81/pi**2) < .5
assert 4**4*exp(-16/pi**2) > .5  # too little separation
assert (1+44*sqrt(6))**2/2 + log(768*44**3) < 6000


def pivot(panels):
    # Composite Simpson on the positive octant in each of four charts.
    grid = [(i*i/panels**2, 1 if i in [0, panels] else 2 if i % 2 == 0 else 4)
            for i in range(panels+1)]
    return 32*fsum(u*v*w/(1+x+y+z)**2 for (x, u), (y, v), (z, w)
                   in product(grid, repeat=3))/(3*panels)**3


vals = [pivot(t) for t in [8, 16, 32, 64]]
errors = [abs(x-pi*pi) for x in vals]
assert all(a > b for a, b in zip(errors, errors[1:]))
assert errors[-1] < 1e-7
pivot_constant = 4*pi*vals[-1]*(pi/2)**3/4/pi**8
assert abs(8*pi**2*pivot_constant-1) < 1e-7
print(json.dumps(dict(log_bounds=[round(log_upper, 5), round(log_lower, 5)],
                      four_chart_integrals=[round(x, 9) for x in vals],
                      expected=round(pi*pi, 9), holonomy=round(pivot_constant, 9))))
