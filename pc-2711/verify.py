"""Exact small cases and seeded numerical checks for the four-rotation formulas."""

from itertools import permutations, product
import json

import numpy as np


def control(blocks):
    d = len(blocks)
    return sum(np.kron(np.diag(np.eye(d, dtype=int)[i]), v) for i, v in enumerate(blocks))


def swap(d):
    return np.eye(d*d, dtype=int).reshape((d,)*4).swapaxes(0, 1).reshape(d*d, d*d)


def reshuffle(gate, d):
    return gate.reshape((d,)*4).transpose(2, 0, 3, 1).reshape(d*d, d*d)


def canonical_phase(matrix, modulus):
    """Finite row/column enumeration with phases written as integral exponents."""
    d = len(matrix)
    def dephase(m):
        return tuple(((m - m[:, [0]] - m[[0], :] + m[0, 0]) % modulus).flat)
    return min(dephase(matrix[np.ix_(rows, cols)]) for rows in permutations(range(d))
               for cols in permutations(range(d)))


def exact_examples():
    d = 3
    eye = np.eye(d, dtype=int)
    cyclic, reflection = eye[[2, 0, 1]], np.diag([1, -1, 1])
    assert not np.array_equal(cyclic @ reflection, reflection @ cyclic)
    for blocks in ((eye, cyclic, reflection), (cyclic, eye, cyclic)):
        row_order, signs = (2, 0, 1), [-1, 1, -1]
        targets = [z * reflection @ blocks[j] @ cyclic.T for z, j in zip(signs, row_order)]
        a = eye[list(row_order)]
        b = np.diag(signs) @ a
        assert np.array_equal(np.kron(a, reflection) @ control(blocks), control(targets) @ np.kron(b, cyclic))
        gate = swap(d) @ control(blocks)
        reshaped = reshuffle(gate, d)
        assert np.array_equal(reshaped.T @ reshaped, np.eye(d*d, dtype=int))
        # Explicit determinant-phase intertwiner from this signed-permutation fixture.
        for i, j in enumerate(row_order):
            x = blocks[j] @ blocks[row_order[0]].T
            y = targets[i] @ targets[0].T
            t = signs[i] * signs[0]
            assert np.array_equal(y @ reflection, t * reflection @ x)
    exponents = np.array([[0, 0, 1], [0, 0, 1], [2, 2, 3]])
    gauge = exponents[[2, 0, 1]][:, [1, 2, 0]] + np.array([[4], [0], [3]]) + np.array([1, 4, 0])
    assert canonical_phase(gauge, 5) == canonical_phase(exponents, 5)
    gauge[1, 1] += 1
    assert canonical_phase(gauge, 5) != canonical_phase(exponents, 5)
    gate = np.zeros((9, 9), dtype=int)
    for i, j in product(range(3), repeat=2):
        gate[3 * ((i+j) % 3) + (i+2*j) % 3, 3*i + j] = 1
    right_blocks = (swap(d) @ gate).reshape((d,)*4).transpose(0, 2, 1, 3).reshape(9, 9)
    for perm in [gate, reshuffle(gate, d), right_blocks]:
        assert np.array_equal(perm.T @ perm, np.eye(9, dtype=int))


def haar(rng, d):
    z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    q, r = np.linalg.qr(z)
    diagonal = np.diag(r)
    return q * (diagonal / np.abs(diagonal))


def distance_checks(rng, d):
    v, w = ([haar(rng, d) for _ in range(d)] for _ in range(2))
    l, m, a, b = [haar(rng, d) for _ in range(4)]
    cv, cw = control(v), control(w)
    traces = np.array([[np.trace((wi @ m).conj().T @ l @ vj) for vj in v] for wi in w])
    rows = np.arange(d)
    orders = list(permutations(range(d)))
    best = max(orders, key=lambda idx: np.abs(traces[rows, idx]).sum())
    prediction = 2*d*d - 2*np.abs(traces[rows, best]).sum()
    mono = np.eye(d)[list(best)]
    phase = np.exp(-1j * np.angle(traces[rows, best]))
    attained = np.linalg.norm(np.kron(phase[:, None] * mono, l) @ cv - cw @ np.kron(mono, m))**2
    difference = np.kron(a, l) @ cv - cw @ np.kron(b, m)
    assert np.linalg.norm(difference)**2 > prediction - 2e-10
    residual = abs(attained - prediction)
    assert residual < 2e-10
    # Extract the blockwise control matching from arbitrary full rotations.
    match = max(orders, key=lambda idx: np.abs(a[rows, idx]).min())
    h = (d+1)**2 // 4
    assert np.abs(a[rows, match]).min() + 2e-12 >= 1/np.sqrt(h)
    error = np.linalg.norm(difference, ord=2)
    for i, j in enumerate(match):
        z = np.exp(1j * (np.angle(a[i, j]) - np.angle(b[i, j])))
        assert np.linalg.norm(z * l @ v[j] - w[i] @ m, ord=2) <= 2*np.sqrt(h)*error + 2e-10
    return float(residual)


def main():
    exact_examples()
    # Chirp phases use integral exponents modulo 2d, including the wraparound.
    # A shift reduces to the complete geometric sum at a nontrivial dth root.
    for d in range(3, 25):
        eta = d % 2
        phases = [k * (k + eta) for k in range(d)]
        for t in range(1, d):
            for k in range(d):
                diff = phases[(k + t) % d] - phases[k] - t*(t+eta) - 2*k*t
                assert diff % (2*d) == 0
        spectrum = np.fft.fft(np.exp(1j*np.pi*np.array(phases)/d))
        assert np.allclose(np.abs(spectrum), np.sqrt(d), atol=1e-11, rtol=0)
    rng = np.random.default_rng(2711)
    residuals = [distance_checks(rng, d) for d in range(3, 7) for _ in range(8)]
    print(json.dumps({"signed_permutation_equivalences": 2, "diagonal_gauge_cases": 2,
                      "outside_example_swap_relative_schmidt_rank": 9,
                      "chirp_distance_dimensions": [3, 24],
                      "assignment_and_Hall_trials": len(residuals), "dimensions": [3, 4, 5, 6],
                      "max_distance_sq_residual": max(residuals)}, indent=2))


if __name__ == "__main__":
    main()
