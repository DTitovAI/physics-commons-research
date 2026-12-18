"""Supporting tests for sections 2 through 7. Standard library, run with assertions."""
import cmath
from fractions import Fraction as F
from math import pi, exp, sqrt

assert __debug__

def cell(z):
    # L=1. Charge every crossed edge in a range covering the test.
    return sum(max(0, i-z) for i in range(-15, 1)) + sum(max(0, z-i) for i in range(1, 16))

for k in range(-400, 401):
    z = F(k, 31)
    assert (z-F(1,2))**2 - (z%1-F(1,2))**2 == 2*cell(z)
assert cell(F(5,2)) > F(3,2)
print("801 rational grid losses. At 5/2 the nearest-edge shortcut undercounts.")

# Two translated tests of one seed must have combined norm tending to one.
# On [0,1] take the first four Fourier modes. The second family is shifted by a
# nonintegral number of frequencies. Cross-Gram norm is bounded by row/column sums.
for N in (8, 64, 512, 4096):
    shift = N + 0.5
    row = max(sum(1/(pi*abs(shift+j-k)) for j in range(4)) for k in range(4))
    col = max(sum(1/(pi*abs(shift+j-k)) for k in range(4)) for j in range(4))
    err = sqrt(row*col)
    assert err <= 4/(pi*(N-3))
    print("two-family Bessel upper, shift", shift, "%.9f" % (1+err))

# Sharp illustration of the topology issue. In a growing basis project onto
# (e0+eN)/sqrt(2). The leading compression stays 1/2, with nonzero defect.
for N in (3, 9, 101):
    c = [F(0)]*(N+1)
    c[0] = c[-1] = F(1,2)
    projection_square_00 = sum(x*x for x in c)
    assert projection_square_00 == c[0]
    assert c[0]-sum(x*x for x in c[:-1]) == F(1,4)
print("weak-limit negative control. Moving projection defect 0, compressed limit defect 1/4")

# Transfer a shared vector between adjacent signs. Equality of first moments
# alone holds for g. Rotating both tests exposes nonstationarity.
def rotated(t):
    v = (1/sqrt(2), 1j/sqrt(2))
    g = (1/sqrt(2), 1/sqrt(2))
    coef = sum(a.conjugate()*b for a,b in zip(v,g))*(cmath.exp(1j*t)-1)
    z = [b+a*coef for a,b in zip(v,g)]
    return abs(z[1])**2-abs(z[0])**2
d = 1e-5
slope = (rotated(d)-rotated(-d))/(2*d)
assert rotated(0) == 0 and abs(abs(slope)-1) < 1e-8
print("shared symmetric vector. Mean zero but absolute first variation %.9f" % abs(slope))

# Cayley multiplier at real arguments. Compare with damped character integral.
# Integral by exact exponential increments, truncated at t=40.
for x in (-7, -1, 0, 0.1, 4):
    q = -1 + 1j*x
    dt = 0.125
    integral = sum(cmath.exp(q*j*dt) for j in range(320))*(cmath.exp(q*dt)-1)/q
    assert abs(1-2*integral-(x-1j)/(x+1j)) < 1e-13

# Direct midpoint integration for the adjoint kernel of the positive-frequency block.
def defect(power, scale):
    vals = []
    h = 0.0005
    for s in (0, 0.25, 1.75):
        integral = sum(exp(-t)*exp(-power*(s+t)) for t in ((j+0.5)*h for j in range(40000)))*h
        vals.append(abs(exp(-power*s)-scale*integral))
    return max(vals)
a, b, c = defect(1,2), defect(2,2), defect(1,1)
assert a < 1e-7 and b > 0.32 and c > 0.49
print("adjoint residuals for kernel, wrong exponent, missing factor 2", "%.3g %.3g %.3g" % (a,b,c))

for k in range(1,7):
    for h in range(2,50):
        eig = [F(h-1,h)]*(k*h)
        n = sum(eig)
        assert n+k == len(eig)
        defect_sum = sum(t*(1-t) for t in eig)
        assert defect_sum == F(k*(h-1),h) <= k
        assert sum(F(1,4) <= t <= F(3,4) for t in eig)*F(3,16) <= defect_sum
print("288 finite spectra. Excess-rank bound approached from below.")
print("Checks passed. No finite-dimensional computation verifies the Fredholm argument.")
