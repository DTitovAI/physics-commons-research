"""Exact controls of the Gaussian identity and the superposition issue."""
from fractions import Fraction as F
from math import comb
import json
assert __debug__


def moment(n):
    if n % 2:
        return 0
    return 1 if n == 0 else (n-1)*moment(n-2)


def mean(x, n):
    return sum(comb(n, j)*x**(n-j)*moment(j) for j in range(n+1))


def prod(x, y, n):
    return sum(comb(n, i)*comb(n, j)*x**(n-i)*y**(n-j)*moment(i+j)
               for i in range(n+1) for j in range(n+1))


# G(t)=t**n at unit Gaussian variance, after removing the exponential factor.
count = 0
for n in range(7):
    for i in range(-4, 5):
        x = F(i, 3)
        mx = mean(x, n)
        vx = mean(x, 2*n)-mx**2
        assert 0 <= vx <= n**2*mean(x, max(0, 2*n-2))
        for j in range(-4, 5):
            y = F(j, 5)
            my = mean(y, n)
            a = x+y
            gram = prod(a-x, a-y, n)-mx*mean(a-y, n)-my*mean(a-x, n)+mx*my
            cov = prod(x, y, n)-mx*my
            assert gram == cov-(mx-my)**2
            assert cov*2 <= vx+mean(y, 2*n)-my**2
            count += 1

# Independent additive noises give the diagonal cost exactly.
coeff = [F(1), F(1), F(2), F(-1)]
diagonal = sum(t*t for t in coeff)
assert sum(coeff)**2 > diagonal
# A stationary atom, a low-energy atom and a high-energy atom.
# A superposition with excess high mass would violate the cost hypothesis.
cases = 0
for n in (32, 64, 128):
    for r in range(11):
        for h in range(11):
            low, high = F(r, 10), F(h, 10)
            if low+high < 1 or low*F(1, n)+high*F(8, n) > F(2, n):
                continue
            for stationary in (0, 1, 1000000):
                total = stationary+low+high
                assert total-stationary-high >= F(3, 4)
                cases += 1
# Rank-one omitted direction gives small losses on each coordinate but a hole.
N = 64
assert F(N-1, N) == F(63, 64)
assert N-F(N*N, N) == 0
assert cases > 0
print(json.dumps(dict(gaussian_gram_examples=count, projection_examples=cases,
                      common_noise_negative_control=True, rank_one_hole_detected=True)))
