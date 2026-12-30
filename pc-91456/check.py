"""Finite diagnostics only. All currents are net left-to-right counts at bond 0."""
from fractions import Fraction as F
from itertools import product
from math import sqrt, pi
from collections import defaultdict


def record_test(n, steps):
    # All equally likely initial strings and clock labels for a fixed number
    # of rings in a reflecting finite system. Reversibility is exact here too.
    start = list(product((0, 1), repeat=n))
    states = {(x, 0, 0, x[:2] == (1, 0)): 1 for x in start}
    for _ in range(steps):
        ready = sum(c for (x, j, m, d), c in states.items()
                    if j == m and x[:2] == (1, 0))
        survives = sum(c for (x, j, m, d), c in states.items() if d and m == 0)
        assert ready == survives
        new = defaultdict(int)
        gain = 0
        for (x, j, m, d), c in states.items():
            for i in range(n-1):
                y = x[:i] + (x[i+1], x[i]) + x[i+2:]
                a = j + ((x[0]-x[1]) if i == 0 else 0)
                new[y, a, max(m, a), d] += c
                gain += c * (max(m, a)-m)
        assert gain == survives
        states = new
    assert sum(states.values()) == 2**n*(n-1)**steps
    return steps


def precision(ts):
    n = len(ts)
    a = [[sqrt(abs(x))+sqrt(abs(y))-sqrt(abs(x-y)) for y in ts]
         + [int(i == j) for j in range(n)] for i, x in enumerate(ts)]
    for i in range(n):
        z = a[i][i]
        assert z > 0
        a[i] = [u/z for u in a[i]]
        for j in range(n):
            if j != i:
                a[j] = [u-a[j][i]*w for u, w in zip(a[j], a[i])]
    assert all(a[i][n+j] <= 1.e-10 for i in range(n) for j in range(n) if i != j)


def powers():
    h = F(1, 4)
    cut = F(4, 5)
    l_min, l_max = cut/4, F(1, 4)
    expenses = {
        "initial": F(7, 32),
        "discard": cut/4,
        "kernel": h+l_max-cut/2,
        "seams": h-l_min/4,
        "cell variance": h-l_min/16,
        "cell high moments": h+(l_max-cut/2)*(F(1, 2)-F(1, 8))
    }
    assert max(expenses.values()) < h-F(1, 128)
    assert h-F(1, 128)+F(1, 256) < h-F(1, 512)
    return max(expenses.values())


if __name__ == "__main__":
    print("Exact finite record increments:", sum(record_test(n, 15) for n in range(2, 10)))
    grids = [list(range(1, 16)), [-8, -3, -1, 2, 3, 8],
             [2.0**(k/3) for k in range(24)]]
    for grid in grids:
        precision(grid)
    print("Sample precision sign tests:", len(grids))
    pairs = 0
    for s, t in product(range(1, 45), repeat=2):
        initial = (sqrt(s)+sqrt(t)-sqrt(s+t))/sqrt(2*pi)/4
        noise = (sqrt(s+t)-sqrt(abs(s-t)))/sqrt(2*pi)/4
        target = sqrt(2/pi)/8*(sqrt(s)+sqrt(t)-sqrt(abs(s-t)))
        assert abs(initial+noise-target) < 1.e-13
        pairs += 1
    print("Covariance checks:", pairs)
    print("Largest error exponent in fixed-time comparison:", powers())
    print("These tests do not verify persistence convergence.")
