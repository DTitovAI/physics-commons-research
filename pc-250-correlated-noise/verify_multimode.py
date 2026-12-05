"""Independent determinant and Gaussian affinity checks for the multimode theorem."""
import json
from fractions import Fraction
from math import prod

import numpy as np


def reconstruct(frame, values):
    return (frame * values) @ frame.conj().T


def random_frame(rng, dim, complex_entries=False):
    data = rng.normal(size=(dim, dim))
    if complex_entries:
        data = data + 1j * rng.normal(size=(dim, dim))
    return np.linalg.qr(data)[0]


def logdet(matrix):
    # Positive definiteness makes a Cholesky log determinant real by construction.
    factor = np.linalg.cholesky(matrix)
    return 2 * np.log(np.diag(factor).real).sum()


def jensen_gap(matrices, weights):
    mean = sum(weight * matrix for weight, matrix in zip(weights, matrices))
    return logdet(mean) - sum(weight * logdet(matrix) for weight, matrix in zip(weights, matrices))


def piecewise(log_spectrum):
    knots = [-3., 0., 1.5]
    slopes = [.25, .95, .03, .70]
    result = slopes[0] * log_spectrum
    for knot, left, right in zip(knots, slopes, slopes[1:]):
        result += (right - left) * np.maximum(log_spectrum - knot, 0)
    return result


def check_spectral_families(rng):
    total = upper_cuts = 0
    transforms = [
        (.44, lambda s: .44 * s),
        (.70, lambda s: .70 * np.clip(s, -2, 2)),
        (.95, piecewise),
    ]
    for dim in (1, 2, 4, 8, 16, 32):
        for count in (2, 3, 5):
            for _ in range(4):
                weights = rng.dirichlet(np.ones(count))
                frames = [random_frame(rng, dim, True) for _ in weights]
                logs = [rng.uniform(-5, 5, dim) for _ in weights]
                matrices = [reconstruct(u, np.exp(s)) for u, s in zip(frames, logs)]
                initial = jensen_gap(matrices, weights)
                for limit, transform in transforms:
                    changed = [reconstruct(u, np.exp(transform(s))) for u, s in zip(frames, logs)]
                    assert jensen_gap(changed, weights) <= limit * initial + 2e-10
                    total += 1
                # Independently inspect every partial sum in the proof at t = 0.4.
                ordered = np.argsort(np.concatenate(logs))[::-1]
                masses = np.repeat(weights, dim)[ordered]
                vectors = np.column_stack([u * np.sqrt(w) for u, w in zip(frames, weights)])[:, ordered]
                spectra = np.concatenate(logs)[ordered]
                factors = np.exp(.6 * spectra + .4 * piecewise(spectra))
                mean = reconstruct(vectors, factors)
                leverage = factors * np.sum(vectors.conj() * np.linalg.solve(mean, vectors), axis=0).real
                differences = np.cumsum(leverage - masses)
                assert differences.min() >= -2e-10 and abs(differences[-1]) < 2e-10
                upper_cuts += len(differences) - 1
    # A map outside the ratio condition expands the gap already in one dimension.
    x = [np.array([[1.]]), np.array([[4.]])]
    assert jensen_gap([a @ a for a in x], [.5, .5]) > jensen_gap(x, [.5, .5])
    return total, upper_cuts


def rational_checks():
    # Three rational eigenbases, unequal weights, and exact powers clear the logarithms.
    angles = [(Fraction(1), Fraction(0)), (Fraction(3, 5), Fraction(4, 5)),
              (Fraction(5, 13), Fraction(12, 13))]
    powers = (3, 2, 1)
    def rotated(pair, angle):
        x, y = pair
        c, s = angle
        return (c*c*x + s*s*y, c*s*(x-y), s*s*x + c*c*y)
    def determinant(matrix):
        a, b, c = matrix
        return a*c - b*b
    def gap_ratio(matrices):
        mean = [sum(k * matrix[j] for k, matrix in zip(powers, matrices)) / 6 for j in range(3)]
        return determinant(mean)**6 / prod(determinant(a)**k for a, k in zip(matrices, powers))
    cases = 0
    for i in range(1, 10):
        for j in range(1, 9):
            spectra = [(Fraction(i, 3), Fraction(7+j)), (Fraction(j, 2), Fraction(10+i)),
                       (Fraction(i+j, 4), Fraction(11+i+j))]
            before = [rotated(pair, angle) for pair, angle in zip(spectra, angles)]
            for fun in (lambda x: max(Fraction(2), min(x, 7)), lambda x: 2 + min(x, 5)):
                after = [rotated(tuple(fun(x) for x in pair), angle) for pair, angle in zip(spectra, angles)]
                assert gap_ratio(after) <= gap_ratio(before)
                cases += 1
    return cases


def log_affinity(left, right, delta):
    # Integrate the square roots of two normal densities.
    half = (left + right) / 2
    return ((logdet(left) + logdet(right)) / 4 - logdet(half) / 2
            - np.dot(delta, np.linalg.solve(half, delta)) / 8)


def oscillator_variances(v, phase_error):
    a = 1 - 2 * phase_error
    base = 1 / (2*a)
    coupling = 2 * np.sqrt(phase_error * (1-phase_error)) / np.sqrt(2*a)
    position = base + coupling**2 * v
    root_scale = 1 + np.sqrt(1 - 1 / (4*base*position))
    return position * root_scale / (2*coupling**2), base * root_scale / 2


def check_quantum(rng):
    total = noncommuting = 0
    errors = [(.133975, .133975), (.134, .134), (.14, .14), (.145, .145),
              (.17, .17), (.28, .28), (.09, .20), (.20, .09)]
    for eb, ep in errors:
        x, y = (1-2*eb)**2, (1-2*ep)**2
        assert x + y - 1 <= x*y / 4
        for dim in (1, 2, 3, 5, 8, 12, 16):
            for _ in range(5):
                pos, mom, bob, latent = [], [], [], []
                for _hypothesis in range(2):
                    frame = random_frame(rng, dim)
                    spec = np.exp(rng.uniform(-5, 6, dim))
                    if dim > 2:
                        spec[0] = 0
                    cov = reconstruct(frame, spec)
                    p, k = oscillator_variances(spec, ep)
                    pos.append(reconstruct(frame, p))
                    mom.append(reconstruct(frame, k))
                    bob.append(cov + np.eye(dim)/x)
                    latent.append(cov)
                delta = rng.normal(size=dim)
                position_overlap = log_affinity(*pos, delta)
                eve = position_overlap + log_affinity(*mom, np.zeros(dim))
                classical = log_affinity(*bob, delta)
                assert eve <= position_overlap + 2e-10 and position_overlap <= classical + 2e-10
                total += 1
                if dim > 1:
                    left, right = latent
                    assert np.linalg.norm(left @ right - right @ left) > 1e-10
                    noncommuting += 1
    variance = 100.
    pos, _ = oscillator_variances(variance, .133)
    bob = variance + (1-2*.133)**-2
    assert pos > bob  # Equal covariances, two distinct means: Eve affinity is larger.
    return total, noncommuting


if __name__ == "__main__":
    rng = np.random.default_rng(16105077)
    families, upper_cuts = check_spectral_families(rng)
    gaussian, noncommuting = check_quantum(rng)
    print(json.dumps({
        "complex_weighted_determinant_checks": families,
        "upper_spectral_cut_checks": upper_cuts,
        "exact_rational_unequal_weight_checks": rational_checks(),
        "gaussian_hypothesis_pairs": gaussian,
        "pairs_with_noncommuting_latent_covariances": noncommuting,
        "expansive_scalar_control": "confirmed",
        "below_threshold_gaussian_control": "confirmed",
        "largest_matrix_dimension": 32,
        "random_seed": 16105077,
    }, indent=2))
