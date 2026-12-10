"""Physical-basis finite-ring checks for the mixed-field Ising spectral estimate."""
import json
from math import pi
import numpy as np


def check_ring(size):
    dim = 2 ** size
    configs = np.arange(dim)
    spin = [1 - 2 * ((configs >> i) & 1) for i in range(size)]
    energy, charge, current = [], [], []
    for site in range(size):
        neighbor = (site + 1) % size
        z = spin[site]
        e = np.diag(z * spin[neighbor] + z)
        e[configs ^ (1 << site), configs] = 1
        j = np.zeros((dim, dim), dtype=complex)
        j[configs ^ (1 << neighbor), configs] = 2j * z * spin[neighbor]
        energy.append(e)
        charge.append(np.diag(z))
        current.append(j)
    H = sum(energy)
    A = charge[0]
    first = H @ A - A @ H
    second = H @ first - first @ H
    assert np.vdot(first, first) == 4 * dim
    assert np.vdot(second, second) == 64 * dim
    for i, e in enumerate(energy):
        assert np.array_equal(H @ e - e @ H, 1j * (current[i-1] - current[i]))
    eigenvalues, vectors = np.linalg.eigh(H)
    gaps = eigenvalues[:, None] - eigenvalues[None, :]
    weights = np.abs(vectors.T @ A @ vectors) ** 2 / dim
    assert abs(weights.sum() - 1) < 1e-12
    momenta = 2 * pi * np.fft.fftfreq(size)
    for width in (.03, .1, .375, 1., 2., 4., 6.):
        measured = weights[np.abs(gaps) <= width].sum()
        lower = np.mean(np.maximum(0., 1 - 2 * np.abs(momenta) / width) ** 2) / 3
        assert measured + 1e-11 >= lower
    return {"sites": size, "dimension": dim, "moments_2_and_4": [4, 64],
            "exact_local_continuity_identities": size, "spectral_windows_checked": 7}


if __name__ == "__main__":
    print(json.dumps([check_ring(size) for size in (5, 6, 7)], indent=2))
