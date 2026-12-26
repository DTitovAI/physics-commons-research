"""Finite exact path tests. Python 3.9+ with assertions enabled."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction
from itertools import product
from math import prod, sqrt
assert __debug__

# Powers of a formal variable via the original single-tick recurrence.
@lru_cache(None)
def poly(d, m):
    if not m:
        return Counter()
    a = poly(d, m-1).copy()
    if d:
        a.update(poly(d-1, 2*m-2))
    else:
        a[m-1, 0] += 1
    return Counter({(j, k+1): z for (j, k), z in a.items()})

# Enumerate the feasible deficits independently and predict exponents from their weights.
def terms(d, m):
    E = d+2+(m-2)*2**d
    def visit(h, t, loss):
        if not h:
            for j in range(t):
                yield j, E-loss-j
            return
        for ell in range(t):
            yield from visit(h-1, 2*(t-1-ell), loss+(2**h-1)*ell)
    return Counter(visit(d, m, 0))

count = 0
for d in range(5):
    for m in range(2, 10):
        row = poly(d, m)
        assert row == terms(d, m)
        top = d+2+(m-2)*2**d
        assert max(k for j, k in row) == top and row[0, top] == 1
        last = 1+(m-2)*2**d
        assert [(k, w) for (j, k), w in row.items() if j == last] == [(d+1, 1)]
        assert max(j for j, k in row) == last
        if m == 2:
            assert row == {(0, d+2): 1, (1, d+1): 1}
        # Rational geometric majorant tested at two inverse expansion factors.
        for x in [Fraction(2, 5), Fraction(1, 2)]:
            bound = prod(1/(1-x**(2**h-1)) for h in range(1, d+1))
            totals = Counter()
            for (j, k), w in row.items():
                totals[j] += w*x**(top-j-k)
            assert max(totals.values()) <= bound
        count += 1
print("Feasible deficit polynomials, extremal paths and two rational bounds:", count, "cases OK")

# Integer block influence of latest kicks in the two-time kernel.
def determinant(a):
    m = [[Fraction(x) for x in row] for row in a]
    ans = 1
    for i in range(len(m)):
        assert m[i][i]
        ans *= m[i][i]
        for j in range(i+1, len(m)):
            q = m[j][i]/m[i][i]
            m[j] = [x-q*y for x, y in zip(m[j], m[i])]
    return ans

@lru_cache(None)
def power(e):
    if e == 0:
        return ((1, 0), (0, 1))
    return tuple((2*x+y, x+y) for x, y in power(e-1))

for N in range(7):
    rows = [poly(N-n, 2**(n+1)) for n in range(N+1)]
    pivots = [max(j for j, k in row) for row in rows]
    assert all(x < y for x, y in zip(pivots, pivots[1:]))
    matrix = [[sum(w*power(k)[u][v] for (j, k), w in row.items() if j == z)
               for z in pivots for v in range(2)] for row in rows for u in range(2)]
    assert determinant(matrix) == 1
print("Two-unit latest-kick minors at cutoffs 0..6: determinant 1")

# For the critical profile use a scalar stable recursion for the normalized
# coefficient at fixed j rather than constructing any giant matrix powers.
x = 2/(3+sqrt(5))
C = prod(1/(1-x**(2**h-1)) for h in range(1, 12))
@lru_cache(None)
def coeff(d, m, j):
    if m < 2 and d:
        return 0.
    if not d:
        return x**j if j < m else 0.
    return sum(x**((2**d-1)*q)*coeff(d-1, 2*(m-1-q), j) for q in range(m))
for j in range(5):
    assert abs(coeff(5, 4, j)-C*x**j) < 1e-10
print("Moving-window product at lag 4 and depth 5, kicks 0..4, tolerance 1e-10: OK")
for r, L in product(range(9), [2, 4, 8, 128]):
    N = r+4
    E = [N-n+2+h*L*2**N-2**(N+1-n) for h in range(1, 5) for n in range(r+1)]
    assert all(t > s for s, t in zip(E, E[1:]))
print("Joint exponent ordering for 36 finite windows: OK")
