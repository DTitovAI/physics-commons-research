"""Certify a lower bound on every occupied segment in weighted vertical windows."""

from fractions import Fraction
from itertools import product

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

WINDOWS = (
    ((1, 2, 3, 3, 2, 1), Fraction(71, 50)),
    ((1, 3, 5, 6, 6, 5, 3, 1), Fraction(1411, 1000)),
)


def check_segment(bonds, floor, start, stop):
    """Return a strictly positive integer comparison vector margin for [start, stop)."""
    length = stop - start
    states = [s for s in product((-1, 0, 1), repeat=length) if sum(s) == 0]
    index = {s: i for i, s in enumerate(states)}
    site_weights = [a + b for a, b in zip((0,) + bonds, bonds + (0,))]
    offset = floor.numerator * sum(site_weights[start:stop])
    rows, cols, data = [], [], []
    for j, state in enumerate(states):
        diagonal = offset
        for i, bond in enumerate(bonds[start : stop - 1]):
            weight = 2 * floor.denominator * bond
            diagonal += weight * state[i] * state[i + 1]
            for sign in (1, -1):
                target = list(state)
                target[i] += sign
                target[i + 1] -= sign
                if abs(target[i]) <= 1 and abs(target[i + 1]) <= 1:
                    rows.append(index[tuple(target)])
                    cols.append(j)
                    data.append(-weight)
        rows.append(j)
        cols.append(j)
        data.append(diagonal)
    mat = sparse.csc_matrix((data, (rows, cols)), shape=(len(states), len(states)))
    assert (mat - mat.T).nnz == 0
    guess = spsolve(mat.astype(float), np.ones(len(states)))
    witness = [round(float(x) * 10**9) for x in guess]
    assert min(witness) > 0
    residual = [0] * len(states)
    for row, col, coeff in zip(rows, cols, data, strict=True):
        assert row == col or coeff <= 0
        residual[row] += coeff * witness[col]
    assert min(residual) > 0
    return len(states), min(residual)


def verify_vertical():
    results = []
    for bonds, floor in WINDOWS:
        length = len(bonds) + 1
        weights = [a + b for a, b in zip((0,) + bonds, bonds + (0,))]
        assert sum(weights) == 2 * sum(bonds)
        reports = [
            check_segment(bonds, floor, left, right)
            for left in range(length) for right in range(left + 1, length + 1)
        ]
        assert len(reports) == length * (length + 1) // 2
        results.append({
            "window": length,
            "coefficient": str(floor),
            "intervals": len(reports),
            "largest_order": max(n for n, _ in reports),
            "minimum_integer_residual": min(r for _, r in reports),
        })
    return results
