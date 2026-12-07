"""Direct six-qubit Born-rule verification, using Gaussian integers.
The source visibility r is specialized at four rational points. Each unblurred
probability is a polynomial of degree at most three in r. This suffices for identity.
"""

from fractions import Fraction as Q
from itertools import product
from math import prod
import json


def times(x, y):
    a, b = x
    c, d = y
    return a * c - b * d, a * d + b * c


def inner(x, y):
    return times((x[0], -x[1]), y)


def dot(a, b):
    z = [inner(x, y) for x, y in zip(a, b)]
    return sum(v[0] for v in z), sum(v[1] for v in z)


# Columns of the four kets, with their common normalization 1/sqrt(8) removed.
# The flattened 2x2 matrix is (I + d.sigma) i sigma_y, up to an irrelevant phase.
tetra = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
E = [[(-x, y), (1 + z, 0), (z - 1, 0), (x, y)] for x, y, z in tetra]
if any(
    dot(a, b) != (8 * int(i == j), 0) for i, a in enumerate(E) for j, b in enumerate(E)
):
    raise ArithmeticError("basis")
trips = list(product(range(4), repeat=3))
singlet = [0, 1, -1, 0]


def row(u, v):
    # Source u's right qubit followed by source v's left qubit.
    return 2 * (u % 2) + v // 2


def ket(a, b, c):
    return {
        (i, j, k): times(E[a][row(j, k)], times(E[b][row(k, i)], E[c][row(i, j)]))
        for i, j, k in trips
    }


def born(ketvec, r):
    n, d = r.numerator, r.denominator
    R = [
        [2 * n * singlet[i] * singlet[j] + (d - n) * (i == j) for j in range(4)]
        for i in range(4)
    ]
    re = im = 0
    for i, v in ketvec.items():
        if v == (0, 0):
            continue
        for j, u in ketvec.items():
            if u == (0, 0):
                continue
            z = prod(R[k][l] for k, l in zip(i, j))
            a, b = inner(v, u)
            re += z * a
            im += z * b
    if im:
        raise ArithmeticError("imaginary probability")
    return Q(re, (4 * d) ** 3 * 8**3)


tests = 0
for abc in trips:
    k, l = [(9, 3), (1, -1), (-3, 1)][len(set(abc)) - 1]
    vector = ket(*abc)
    for r in (Q(0), Q(1, 3), Q(2, 3), Q(1)):
        q = born(vector, r)
        if q != (1 + (k * r + l * r * r * (3 + r)) / 4) / 64:
            raise ArithmeticError((abc, r, q))
        tests += 1
print(
    json.dumps(
        dict(
            basis_checked=True,
            ordered_triples=64,
            visibility_nodes=["0", "1/3", "2/3", "1"],
            comparisons=tests,
            matched=True,
        )
    )
)
