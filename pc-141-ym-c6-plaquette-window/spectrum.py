"""Controls for sections 4 and 6. Only standard-library Python is needed."""
from math import factorial, cos, sin, fsum, exp, pi
from fractions import Fraction as Q
import json
assert __debug__
# A one-dimensional score with an exterior parameter b. The exterior
# variable is held fixed in the derivative. Both signs of b are tested.
cases = 0
for b in (-.7,-.2,.3,.8):
    tests = []
    m = 1024
    for i in range(m):
        x = 2*pi*i/m
        w = 1+b*cos(x)
        V = b*sin(x)/w
        DV = b*(cos(x)+b)/(w*w)
        F = sin(x)+.5*cos(2*x)
        DF = cos(x)-sin(2*x)
        z = F-V
        tests.append((w*F*F, w*(z*z+2*DF-DV), w*(z*z+2*DF+DV)))
    actual, formula, wrong = (fsum(a)/m for a in zip(*tests))
    assert abs(actual-formula)<1e-12
    assert abs(actual-wrong)>.01
    cases += 1
# Check the factors of the continuum limit from convolution of E^3/3!
# with itself and from integrating the resulting E^7/7! on [u,v].
assert (Q(1,4)-Q(3,5)+Q(3,6)-Q(1,7))/factorial(3)**2 == Q(1,factorial(7))
for u,v in ((0,1),(1,2),(3,9)):
    assert Q(v**8-u**8,8*factorial(7))==Q(v**8-u**8,factorial(8))
# Two test spectra, in units of D. Retain energies in [g,1] with density
# E^7/7!. For g=0 the mass vanishes. For g=1/N it is positive.
def tail(x):
    return exp(-x)*fsum(x**j/factorial(j) for j in range(8))
controls = 0
for N in (64, 101, 256, 1000, 4096):
    for t in sorted(set((64, (N+64)//2, N))):
        uncut = 1-tail(t)
        cut = tail(t/N)-tail(t)
        assert abs(uncut-1) < t**(-2)
        assert -1e-14 <= uncut-cut <= (t/N)**8/factorial(8)+1e-14
        assert cut>.999
        controls += 1
    for j in range(5):
        n = int(N**.5)
        moment = (tail((j+1)*n/N)-tail((j+1)*n))/(j+1)**8
        assert 0 < moment <= (1+1e-14)/(j+1)**8
print(json.dumps(dict(proxy_checks=cases, incorrect_sign_controls=cases,
                      spectral_shapes=2, moment_tests=25, lag_pairs=controls)))
