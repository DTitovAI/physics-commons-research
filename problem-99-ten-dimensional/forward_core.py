"""Trace through OpenAI equations (6.3)--(6.5) on matrix units, with integer arithmetic."""
from itertools import combinations, product

import numpy as np


# The four numerical arrays in equation (7.1), OpenAI, September 27, 2026.
PENCIL = (
    ((6, 0, 0, 0), (0, 6, 0, 0), (0, 0, 6, 0), (0, 0, 0, 6),
     (0, 0, 0, 0), (0, 0, 0, 0)),
    ((-12, 0, 0, 0), (0, -6, 0, 0), (0, 0, 6, 0), (0, 0, 0, 12),
     (-6, 0, 6, 6), (-6, -6, 6, 0)),
    ((0, 6, -2, 0), (6, 6, 0, 2), (-2, 0, 10, 0), (0, 2, 0, 24),
     (0, 0, 0, 6), (0, -6, 6, -6)),
    ((0, 0, -4, -3), (0, -2, -3, -4), (-4, -3, 11, 6), (-3, -4, 6, 25),
     (6, 6, 0, 0), (0, -6, 6, 6)),
)


def core():
    m = np.asarray(PENCIL, dtype=object)
    site = {(i, j): m[i].T @ m[j] for i, j in product(range(4), repeat=2)}
    tensor = np.empty((256, 256), dtype=object)
    for num, (i, j, k, l) in enumerate(product(range(4), repeat=4)):
        tensor[:, num] = np.kron(site[i, k], site[j, l]).ravel()

    pairs = list(combinations(range(4), 2))
    exterior = np.zeros((16, 6), dtype=object)
    symmetric = np.zeros((16, 10), dtype=object)
    star = np.zeros((6, 6), dtype=object)
    for a in range(4):
        symmetric[5*a, a] = 2
    for col, (a, b) in enumerate(pairs):
        exterior[4*a+b, col] = 1
        exterior[4*b+a, col] = -1
        c, d = sorted(set(range(4)) - {a, b})
        perm = (a, b, c, d)
        inversions = sum(perm[i] > perm[j] for i, j in combinations(range(4), 2))
        star[pairs.index((c, d)), col] = (-1)**inversions
        for k in (0, 1):
            sign = (-1)**(k*(col % 2))
            symmetric[4*a+b, 4+2*(col//2)+k] = sign
            symmetric[4*b+a, 4+2*(col//2)+k] = sign
    assert np.array_equal(symmetric.T @ symmetric, 4*np.eye(10, dtype=object))
    assert np.array_equal(exterior.T @ exterior, 2*np.eye(6, dtype=object))
    # These two integer changes of basis give 8 times S on matrix units.
    s = np.kron(exterior, exterior).T @ tensor @ np.kron(symmetric, symmetric)
    first = s.reshape(36, 10, 10).swapaxes(1, 2).reshape(36, 100)
    transposed_output = s.reshape(6, 6, 100).swapaxes(0, 1).reshape(36, 100)
    second = (np.kron(star, star) @ transposed_output).T
    operation = second @ first
    j = operation.reshape(10, 10, 10, 10).transpose(2, 0, 3, 1).reshape(100, 100)
    assert j[0, 0] == 64 * 10077696  # The source's explicit product expectation.
    assert np.array_equal(j, j.T)
    return j
