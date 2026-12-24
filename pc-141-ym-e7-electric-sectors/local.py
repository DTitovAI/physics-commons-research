"""Positive moments, a delayed violation and two projected trace ratios."""
from fractions import Fraction as F
from itertools import product, combinations
from math import log, exp, ceil
import json
assert __debug__


def score(measure, r, j):
    return sum(w*(x-r)*x**(2*j) for x, w in measure)


def cost(r, j):
    return r**(2*j+1)*(2*j)**(2*j)/(2*j+1)**(2*j+1)


r, s = F(3, 5), F(4, 5)
delays = 0
for m in (1, 2, 5, 10, 50, 200):
    y = r*2*m/(2*m+1)
    odds = (r-y)/(s-r)*(y/s)**(2*m)
    w = odds/(1+odds)
    measure = [(y, 1-w), (s, w)]
    assert all(score(measure, r, j) < 0 for j in range(m))
    assert score(measure, r, m) == 0
    assert score(measure, r, m+1) == (s-r)*w*s**(2*m)*(s*s-y*y) > 0
    assert (r-y)*y**(2*m) == cost(r, m)
    delays += 1

bounds = 0
for a, b, d in product(range(1, 7), repeat=3):
    measure = [(F(1, 4), F(a, a+b+d)), (s, F(b, a+b+d)), (F(9, 10), F(d, a+b+d))]
    vals = [score(measure, r, j) for j in range(25)]
    for j in range(10):
        eps = max(F(0), max(vals[:j+1]))
        assert F(b+d, a+b+d)*(s-r)*s**(2*j) <= eps + cost(r, j)
        assert max(vals)-eps <= cost(r, j)
        bounds += 1

# Measured slopes with a vacuum eigenvalue scaled by an arbitrary positive constant.
# The logarithms here are numerical diagnostics. The identities above are rational.
ratios = 0
for h, f, n, j in product((.13, .5, .92), (.27, .7, .991), (2, 4), (2, 7, 20, 80)):
    neutral = [1., h, h/2]
    charged = [f, f, f/3, f/3]
    scale = 1.12
    A = log(sum(neutral+charged))

    def tr(z, k):
        return sum((x*scale)**(n*k) for x in z)

    def exterior(k):
        return sum((x*y*scale**2)**(n*k) for x, y in combinations(neutral, 2))

    for p, base, signal in [(2, h, exterior), (1, f, lambda k: tr(charged, k))]:
        H = -log(signal(j+1)/signal(j)*(tr(neutral, j)/tr(neutral, j+1))**p)
        assert (1-1/j)*H-p*A/j-1e-10 <= -n*log(base) <= H+p*A/(j-1)+1e-10
        ratios += 1
    for K in (1, 7, 25):
        U = tr(neutral+charged, K)**(1/K)
        assert 1-1e-12 <= U/scale**n <= exp(A/K)+1e-12
        assert abs(h**(n*j)-(h**n*scale**n/U)**j) <= j*A/K+1e-12

# Anisotropic product: a first-axis measurement misses an arbitrarily slow second axis.
for N in (10, 100, 1000):
    t = [F(1, 2), 1-F(1, N), F(1, 3)]
    bases = [(u, (t[0] if u[0] else 1)*(t[1] if u[1] else 1)*(t[2] if u[2] else 1))
             for u in product(range(3), repeat=3) if any(u)]
    assert max(z for u, z in bases if u[0]) == F(1, 2)
    assert max(z for u, z in bases) == 1-F(1, N)
    measure = [(r/2, 1-F(1, N)), (1-F(1, N), F(1, N))]
    assert max(score(measure, r, k) for k in range(60)) <= F(1, N)

constants = 0
for u, v, R in product((.2, .5, .7, .95), (.2, .7, .95), (2, 4, 20, 80)):
    if u >= v:
        continue
    e = exp(-R)
    J = ceil((R-log(R))/(-2*log(u)))
    theta = log(v)/log(u)
    raw = (e+u**(2*J+1)/(2*J+1))/((v-u)*v**(2*J))
    assert raw <= (1-2*log(u)*u)*e**(1-theta)*R**(-theta)/(v*v*(v-u))
    constants += 1

print(json.dumps(dict(delayed_violations=delays, exact_inequalities=bounds,
                      slope_bounds=ratios, log_rate_checks=constants, rectangle_controls=3)))
