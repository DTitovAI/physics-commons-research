"""Build exact Bernstein lower coefficients for the antipodal-pair inequality."""

import json
import sys
from collections import defaultdict
from fractions import Fraction as Q
from functools import reduce
from math import comb, isqrt, lcm
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SCALE = 1 << 100


def add(a, b):
    return [
        (a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
        for i in range(max(len(a), len(b)))
    ]


def scale(a, c):
    return [v * c for v in a]


def mul(a, b):
    p = [0] * (len(a) + len(b) - 1)
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            p[i + j] += v * w
    return p


def power(a, n):
    return reduce(mul, [a] * n, [1])


def chebyshev(x, n):
    p = [[1], x]
    for _ in range(2, n + 1):
        p.append(add(scale(mul(x, p[-1]), 2), scale(p[-2], -1)))
    return p


def tensor_add(table, a, b, c, weight):
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if x and y:
                for k, z in enumerate(c):
                    if z:
                        table[i, j, k] += weight * x * y * z


def expanded_kernel(data):
    d, kmax = data["D"], data["K"]
    assert (d, kmax) == (3, 6)
    m, h = Q(data["m"]), Q(data["h"])
    cp = chebyshev([0, 1], kmax)
    zp = chebyshev([0, 1 / m], d)
    table = defaultdict(Q)
    table[0, 0, 0] = Q(data["g"])
    eta = Q(data["eta"])
    defect = power([-h * h, 0, 1], 2)
    tensor_add(table, defect, [1], [1], eta)
    tensor_add(table, [1], defect, [1], eta)
    angular = mul(mul([1, 1], [0, 0, 1]), power([-Q(1, 2), 0, 1], 2))
    tensor_add(table, [1], [1], angular, eta)
    matrices = iter(data["grams"])
    for k in range(kmax + 1):
        for parity in range(2):
            vanish = (k % 8 == 0 and parity == 0) or (k % 8 == 4 and parity == 1)
            ids = list(range(parity, d + 1 - 2 * vanish, 2))
            if not ids:
                continue
            basis = [
                mul(zp[i], scale([-h * h, 0, 1], 1 / (m * m))) if vanish else zp[i]
                for i in ids
            ]
            F = [[Q(v) for v in row] for row in next(matrices)]
            n = len(basis)
            assert len(F) == n and all(len(row) == n for row in F)
            assert all(F[i][j] == F[j][i] for i in range(n) for j in range(n))
            assert n in (1, 2) and F[0][0] > 0
            if n == 2:
                assert F[0][0] * F[1][1] > F[0][1] ** 2
            for i, a in enumerate(basis):
                for j, b in enumerate(basis):
                    tensor_add(table, a, b, cp[k], F[i][j])
                    tensor_add(table, mul(a, b), [1], [1], F[i][j] / 14)
                    tensor_add(table, [1], mul(a, b), [1], F[i][j] / 14)
    assert next(matrices, None) is None
    return table


def sqrt_bounds(x):
    grid = 10**65
    low = isqrt(x.numerator * grid**2 // x.denominator)
    return Q(low, grid), Q(low + 1, grid)


def pole_minorant(h):
    # u can be any nonnegative rational near tan(latitude*/2)^2.
    rlo, _ = sqrt_bounds(1 - h * h)
    u = Q((h * h / (1 + rlo) ** 2) * 10**50 // 1, 10**50)
    slo, shi = sqrt_bounds(1 + u)
    lo2, hi2 = sqrt_bounds(Q(2))
    assert slo - u / (2 * slo) - u * u / 8 > 0 and 1 / (2 * shi) + u / 4 > 0
    co = [
        lo2 * (slo - u / (2 * slo) - u * u / 8),
        lo2 * (1 / (2 * shi) + u / 4),
        -hi2 / 8,
    ]
    return [Q((v * 10**52) // 1, 10**52) for v in co]


def conv(a, b):
    shape = tuple(x + y - 1 for x, y in zip(a.shape, b.shape))
    out = np.zeros(shape, dtype=object)
    for index in np.ndindex(a.shape):
        v = a[index]
        if v:
            region = tuple(slice(i, i + n) for i, n in zip(index, b.shape))
            out[region] += v * b
    return out


def padded_sum(a, b):
    shape = tuple(max(x, y) for x, y in zip(a.shape, b.shape))
    out = np.zeros(shape, dtype=object)
    for v in (a, b):
        out[tuple(slice(n) for n in v.shape)] += v
    return out


def arrays(data):
    t = expanded_kernel(data)
    co = pole_minorant(Q(data["h"]))
    den = lcm(*(v.denominator for v in [*t.values(), *(a / 7 for a in co)]))
    plus, minus = [1, 0, 1], [1, 0, -1]
    d = mul(power(plus, 6), minus)
    mono = [scale(mul([0] * j + power(plus, 6 - j), minus), 2**j) for j in range(7)]
    p = np.zeros((17, 17, 8), dtype=object)
    for (i, j, k), val in t.items():
        u, v = mono[i], mono[j]
        p[: len(u), : len(v), k] += int(val * den) * np.outer(
            np.array(u, dtype=object), v
        )
    u = mul(
        power(plus, 6),
        [int(co[0] * den / 7), 0, int(co[1] * den / 7), 0, int(co[2] * den / 7)],
    )
    v = np.outer(np.array(u, dtype=object), d)
    p[: len(u), : len(d), 0] -= v
    p[: len(d), : len(u), 0] -= v.T
    D = np.outer(np.array(d, dtype=object), d)[:, :, None]
    base = np.outer(np.array(plus, dtype=object), plus)[:, :, None]
    dot = np.zeros((3, 3, 2), dtype=object)
    dot[1, 1, 0] = 4
    dot[:, :, 1] = np.outer(np.array(minus, dtype=object), minus)
    diff = padded_sum(base, -dot)
    principal = padded_sum(den**2 * conv(base, conv(D, D)), -2 * conv(diff, conv(p, p)))
    return principal, den**2


def bernstein_axis(degree, lo, hi):
    a, b = Q(lo), Q(hi)
    rows = [
        [
            sum(
                Q(comb(i, j) * comb(k, j), comb(degree, j))
                * a ** (i - j)
                * (b - a) ** j
                for j in range(min(i, k) + 1)
            )
            for i in range(degree + 1)
        ]
        for k in range(degree + 1)
    ]
    d = lcm(*(x.denominator for row in rows for x in row))
    return np.array([[int(x * d) for x in row] for row in rows], dtype=object), d


def lower_coefficients(poly, den, limits=None):
    if limits is None:
        # The first latitude may be nonnegative by simultaneous reflection.
        limits = [(0, Q(1, 3)), (-Q(1, 3), Q(1, 3)), (-1, 1)]
    for axis, (a, b) in enumerate(limits):
        t, d = bernstein_axis(poly.shape[axis] - 1, a, b)
        moved = np.moveaxis(poly, axis, 0)
        res = (t @ moved.reshape(moved.shape[0], -1)).reshape(moved.shape)
        poly = np.moveaxis(res, 0, axis)
        den *= d
    return (poly * SCALE) // den


def export(dest):
    data = json.loads((HERE / "axial-kernel.json").read_text())
    with Path(dest).open("w") as out:
        polynomial, denominator = arrays(data)
        b = lower_coefficients(polynomial, denominator)
        assert all(abs(x) < 2**124 for x in b.flat)
        print(*b.shape, file=out)
        for x in b.flat:
            print(x, file=out)


if __name__ == "__main__":
    export(sys.argv[1])
