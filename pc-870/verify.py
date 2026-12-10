"""Reproduce the finite checks in proof.md using Python 3 and NumPy."""

from fractions import Fraction
from itertools import permutations, product
import json

import numpy as np


def integer_kraus():
    matrices = np.zeros((3, 3, 3), dtype=int)
    for i, a, b in permutations(range(3)):
        inversions = (i > a) + (i > b) + (a > b)
        matrices[i, a, b] = (-1) ** inversions
    return matrices


def exact_checks(matrices):
    eye = np.eye(3, dtype=int)
    for i, j in product(range(3), repeat=2):
        unit = np.outer(eye[i], eye[j])
        gram = matrices[i].T @ matrices[j]
        assert np.array_equal(gram, int(i == j) * eye - unit.T)
        assert np.array_equal(gram.trace() * eye - 2 * gram.T, 2 * unit)
        channel = sum(a @ unit @ a.T for a in matrices)
        assert np.array_equal(channel, unit.trace() * eye - unit.T)
    swap = np.eye(9, dtype=int).reshape(3, 3, 3, 3).swapaxes(0, 1).reshape(9, 9)
    eye9 = np.eye(9, dtype=int)
    even, odd = eye9 + swap, eye9 - swap
    assert np.array_equal(odd @ even, np.zeros_like(eye9))
    assert np.array_equal(2 * (eye9 - 2 * swap), 3 * odd - even)
    for doubled_projector, factor in [(odd, 2), (even, 4)]:
        marginal = doubled_projector.reshape(3, 3, 3, 3).trace(axis1=1, axis2=3)
        assert np.array_equal(marginal, factor * eye)
    for n in range(1, 41):
        d = 3**n
        new, prior = Fraction(1, 8 * 25**n), Fraction(1, 16 * d**6)
        assert new >= Fraction(1, 8 * d**4)
        assert 2 * 25**n * new == Fraction(1, 4)
        assert new / prior == 2 * Fraction(729, 25)**n


def tensor_inverse(hermitian, n, rank):
    """Apply X -> tr(X) I - 2 transpose(X) on each indicated qutrit."""
    dims = (3,) * n + (rank,)
    data = hermitian.reshape(dims + dims)
    for site in range(n):
        front = np.moveaxis(data, (site, site + len(dims)), (0, 1))
        mapped = -2 * front.swapaxes(0, 1).copy()
        partial_trace = sum(front[i, i] for i in range(3))
        for i in range(3):
            mapped[i, i] += partial_trace
        data = np.moveaxis(mapped, (0, 1), (site, site + len(dims)))
    return data.reshape(hermitian.shape)


def trace_norm(h):
    return np.abs(np.linalg.eigvalsh(h)).sum()


def check_isometry(v, basis, n, r, s):
    d = len(basis)
    tol = 3e-9
    eye = np.eye(d * r)
    assert np.linalg.norm(v.conj().T @ v - eye) < tol
    blocks = v.reshape(d, s, d, r).transpose(1, 3, 0, 2)
    coeff = np.einsum("iab,stab->ist", basis.conj(), blocks)
    projected = sum(np.kron(k, b) for k, b in zip(basis, coeff))
    p = np.linalg.norm(v - projected)**2 / (d * r)
    # Build the normalized Choi state independently, with input as first index.
    flat = blocks.transpose(0, 1, 3, 2).reshape(s * r, d * d)
    j = flat.T @ flat.conj() / (d * r)
    key = basis.swapaxes(1, 2).reshape(d, d * d)
    projector = key.T @ key.conj()
    tested_p = np.trace((np.eye(d * d) - projector) @ j)
    assert abs(p - tested_p) < tol
    assert p <= trace_norm(j - projector / d) / 2 + tol
    gram_error = projected.conj().T @ projected - eye
    c = coeff.transpose(1, 0, 2).reshape(s, d * r)
    inverse = tensor_inverse(gram_error, n, r)
    residual = np.linalg.norm(inverse - (c.conj().T @ c - eye))
    assert residual < tol
    assert trace_norm(gram_error) <= 2 * d * r * np.sqrt(p) + tol
    assert max(0, d * r - s) <= trace_norm(inverse) + tol
    assert trace_norm(inverse) <= 5**n * trace_norm(gram_error) + tol
    assert s / r + tol >= d * (1 - 2 * 5**n * np.sqrt(p))
    return float(residual)


def main():
    seeds = integer_kraus()
    exact_checks(seeds)
    rng = np.random.default_rng(870)
    largest, cases = 0.0, 0
    for n in (1, 2):
        one = seeds / np.sqrt(2)
        basis = one if n == 1 else np.array([np.kron(a, b) for a, b in product(one, repeat=2)])
        d = len(basis)
        for r in (1, 2, 3):
            for s in sorted({r, max(r, d * r - 1), d * r, d * r + 1}):
                shape = (d * s, d * r)
                gaussian = rng.normal(size=shape) + 1j * rng.normal(size=shape)
                samples = [np.linalg.qr(gaussian)[0]]
                if s >= d * r:
                    env = np.eye(s)[:, :d * r].reshape(s, d, r).transpose(1, 0, 2)
                    exact = sum(np.kron(k, b) for k, b in zip(basis, env))
                    # The polar factor preserves column phases as the perturbation vanishes.
                    perturbed = exact + 1e-4 * gaussian
                    u, _, vh = np.linalg.svd(perturbed, full_matrices=False)
                    samples.extend([exact, u @ vh])
                for v in samples:
                    largest = max(largest, check_isometry(v, basis, n, r, s))
                    cases += 1
    print(json.dumps({"integer_kraus_products": 9, "exact_threshold_checks_n": [1, 40],
                      "one_copy_old": "1/11664", "one_copy_new": "1/200",
                      "one_copy_ratio_to_Alexander": "1458/25",
                      "two_copy_old": str(Fraction(1, 16 * 9**6)),
                      "two_copy_new": str(Fraction(1, 8 * 25**2)),
                      "two_copy_ratio_to_Alexander": str(2 * Fraction(729, 25)**2),
                      "mixed_environment_isometries": cases,
                      "largest_gram_reconstruction_residual": largest}, indent=2))


if __name__ == "__main__":
    main()
