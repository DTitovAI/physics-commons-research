"""Finite charge arithmetic, real Fourier inversion and spectral controls."""
from fractions import Fraction as F
from itertools import product, combinations
from math import prod, sqrt, cos, sin, pi, ceil, exp, log
import json
assert __debug__


def check_orders(mods):
    B = tuple(product(*(range(q) for q in mods)))
    z = B[0]

    def mul(k, u):
        return tuple(k*t % q for t, q in zip(u, mods))

    def sub(u, v):
        return tuple((x-y) % q for x, y, q in zip(u, v, mods))

    def order(u):
        return next(k for k in range(1, len(B)+1) if mul(k, u) == z)

    r = max(map(order, B))
    seen = set()
    for charge in product(B, repeat=3):
        if not any(c != z for c in charge):
            continue
        l = next(k for k in range(1, r+1) if all(mul(k, u) == z for u in charge))
        p = next(j for j in range(2, l+1) if l % j == 0)
        k = l//p
        a = [mul(k, t) for t in charge]
        if p == 2:
            if a[0] == a[1] == a[2]:
                t, weight = a[0], 3
            else:
                i, j = next((i, j) for i, j in combinations(range(3), 2) if a[i] != a[j])
                t, weight = sub(a[i], a[j]), 2
                assert t == sub(a[j], a[i])
        else:
            t = mul(2, next(u for u in a if u != z))
            weight = 1
        assert order(t) == p
        basis = min(mul(s, t) for s in range(1, p))
        s = min(abs(s) for s in range(1-p, p) if mul(s, t) == basis)
        assert s*k <= r
        if mods == (3,):
            assert s*k == 1
        seen.add((basis, weight))
    return len(seen)


orders = [check_orders(x) for x in [(1,), (2,), (3,), (4,), (2, 2), (5,), (6,), (9,)]]
assert orders == [0, 2, 1, 2, 6, 1, 3, 1]

A = list(product(range(3), repeat=3))
wt = lambda x: sum(t != 0 for t in x)
dot = lambda x, y: sum(t*u for t, u in zip(x, y)) % 3
co = lambda x, y: F(-1, 2) if dot(x, y) else F(1)
assert [sum(wt(x) == i for x in A) for i in range(4)] == [1, 6, 12, 8]
M = [[3, 0, -4], [0, -3, 2], [-3, 3, -1]]
for y in A[1:]:
    assert [sum(co(x, y) for x in A if wt(x) == i) for i in range(1, 4)] == M[wt(y)-1]
vertices = [(F(1, 2), F(3, 4)), (F(5, 4), F(3, 4)), (F(2), F(3))]
for x, y in vertices+[(F(1), F(1)), (F(1), F(1, 2)), (F(1, 4), F(1)), (F(2), F(1))]:
    s = [0, 1, x, y]
    q = {v: -sum(co(u, v)*s[wt(u)] for u in A)/27 for v in A[1:]}
    if (x, y) in vertices:
        assert min(q.values()) == 0 and len({wt(v) for v in q if q[v] > 0}) == 1
    if (x, y) in vertices+[(1, 1)]:
        assert min(q.values()) >= 0
        for u in A:
            assert sum(rate*(1-co(u, v)) for v, rate in q.items()) == s[wt(u)]
        for time in [0, .01, 1, 10]:
            law = [sum(float(co(u, v))*exp(-time*s[wt(u)]) for u in A)/27 for v in A]
            assert min(law) >= -1e-14 and abs(sum(law)-1) < 1e-12
    else:
        assert min(q.values()) < 0

# Check nonlinear operations and the root rounding at nonunit moduli.
cs = [r*complex(cos(a*pi/14), sin(a*pi/14)) for r in [0., .3, 1., 2.] for a in range(28)]
def phase(x):
    return x/abs(x) if x else 1.
for p in [2, 3, 5]:
    roots = [complex(cos(2*pi*i/p), sin(2*pi*i/p)) for i in range(p)]
    for x in cs:
        assert min(abs(x-u) for u in roots) <= abs(abs(x)*phase(x)**p-1)+1e-12
    for x, y in product(cs, repeat=2):
        assert abs(abs(x)*phase(x)**p-abs(y)*phase(y)**p) <= p*abs(x-y)+1e-12
        for radius in [.1, 1., 1.1]:
            assert abs(min(radius, abs(x))*phase(x)-min(radius, abs(y))*phase(y)) <= abs(x-y)+1e-12
# Numerical constants and return lengths.
for cap, s in product([0, 1, 100, 10**4], [.001, .1, .5, 1, 4]):
    J = 2+ceil((cap+log(8))/s)
    assert cap-s*J <= -log(8)+1e-10 and log(2)+cap-2*s*(J-1) <= -log(4)-s*J
assert 9/(1-6*sqrt(2/1024)) < 13 and 3*(3+sqrt(18)) < 22
print(json.dumps(dict(test_counts=orders, fourier_rows=M, vertices=3,
                      exterior_points_rejected=3, charge_count=len(A)-1, complex_samples=len(cs))))
