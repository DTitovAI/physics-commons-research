"""Exact tests of scale exponents and the effect of a missing cancellation."""
from fractions import Fraction as Q

cases = hard = bad = 0
for d in range(1, 15):
    for j in range(1, 10 * (d + 2)):
        s = -2 + Q(j, 10)
        a = (d - s) / 2
        assert d + 2 - 2*a > 0 and a < d+1
        if d == 1 and s == -1:
            continue
        # At lengths j>T the local tail of the exterior test uses
        # d-a+1, not d-a. Equality would also break the summation.
        if d-a <= 0:
            bad += 1
        assert d-a+1 > 0
        sigma = max(Q(0), -s)
        if sigma > a:
            assert d == 1 and 1 < sigma < 2
            lam = (1 + 1/a)/2
            g = min(1-lam, 1-sigma/a+lam*(sigma-1))
            assert 1-sigma/a < 0
            hard += 1
        else:
            # Use half the order as the cost power for log interactions.
            g = 1 - (a/2 if s == 0 else sigma)/a
        assert g > 0 and sigma < 2*a
        beta = g/(4*(d+a))
        assert 0 < beta < Q(1, 2)
        assert g-beta*(d+a) > 0
        assert a > 0 and beta*a > 0
        cases += 1
assert bad > 0 and hard == 9
print('Scale inequalities, exact rational instances', cases)
print('One-dimensional exceptional power instances', hard)
print('Lost decay without the mean-zero gain', bad)

# Haar-scale illustration of the obstruction to ignoring the jump.
# For a=1 in one dimension and eta=delta_0, w is a step function.
def av(center, radius):
    return Q(max(0, center+radius)-max(0, center-radius), 2*radius)
for j in range(20):
    r = 2**j
    assert av(8*r, r) == av(16*r, 2*r) == 1
    assert av(-8*r, r) == av(-16*r, 2*r) == 0
    assert av(8*r, r)-av(-8*r, r) == 1
print('Flat-wall step has zero same-side increments but a unit jump')
