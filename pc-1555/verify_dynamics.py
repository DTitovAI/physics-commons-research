"""Propagate physical jump operators and integrate the entire output in time. Requires NumPy."""
import numpy as np


def physical_system(spectrum, change):
    values = np.array(sorted(x for x in spectrum if x > 0))
    m, n = len(values), len(spectrum)
    roots = np.sqrt(values)
    guided = np.zeros(n)
    guided[:m] = roots
    loss = np.zeros((n, n))
    hamiltonian = np.zeros((n, n), dtype=complex)
    if m:
        offsets = np.append(1 / values - 1, 0)
        for k in range(m):
            loss[k, :k + 1] = np.sqrt(offsets[k] - offsets[k + 1]) * roots[:k + 1]
            for j in range(k):
                hamiltonian[k, j] = -0.5j * roots[j] / roots[k]
                hamiltonian[j, k] = np.conj(hamiltonian[k, j])
    for k in range(m, n):
        loss[k, k] = 1.0
    expected = (change[:, :m] * values) @ change[:, :m].conj().T
    return change @ hamiltonian @ change.conj().T, guided @ change.conj().T, loss @ change.conj().T, expected


def integrate(hamiltonian, guided, loss, step, duration):
    generator = -1j * hamiltonian - (np.outer(guided.conj(), guided) + loss.conj().T @ loss) / 2
    row = guided.astype(complex).copy()
    gram = np.zeros_like(hamiltonian, dtype=complex)
    steps = int(round(duration / step))
    assert abs(steps * step - duration) < 1e-10
    for _ in range(steps):
        k1 = row @ generator
        y2 = row + (step / 2) * k1
        k2 = y2 @ generator
        y3 = row + (step / 2) * k2
        k3 = y3 @ generator
        y4 = row + step * k3
        k4 = y4 @ generator
        # The same fourth-order Runge--Kutta stages evolve dK/dt = row* row.
        gram += (step / 6) * (
            np.outer(row.conj(), row) + 2 * np.outer(y2.conj(), y2)
            + 2 * np.outer(y3.conj(), y3) + np.outer(y4.conj(), y4)
        )
        row += (step / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
    return gram


def rotation(n, complex_basis, rng):
    matrix = rng.normal(size=(n, n))
    if complex_basis:
        matrix = matrix + 1j * rng.normal(size=(n, n))
    q, _ = np.linalg.qr(matrix)
    return q


def mixed_observables(columns, modes, residual):
    # Each column specifies a successful joint one-photon/residual amplitude.
    n = columns.shape[1]
    assert np.linalg.norm(columns, ord=2) <= 1 + 1e-12
    amplitudes = columns.reshape(modes, residual, n)
    optical = [a @ a.conj().T for a in amplitudes.transpose(2, 0, 1)]
    p = np.array([np.trace(x).real for x in optical])
    products = np.array([[np.trace(x @ y).real for y in optical] for x in optical])
    total = np.sum(products)
    diagonal = np.trace(products)
    s = np.sum(p)
    whole = int(np.floor(s / residual + 1e-12))
    ceiling = whole * residual ** 2 + (s - whole * residual) ** 2
    assert total <= ceiling + 1e-11
    assert total - diagonal <= (1 - 1 / n) * total + 1e-11
    return p, (total - diagonal) / (s * s - p @ p), total, ceiling


def residual_tests(rng):
    for d in (1, 2, 3, 4):
        modes, n = 4, 6
        rank = min(n, d * modes)
        output = rotation(d * modes, True, rng)[:, :rank]
        source = rotation(n, True, rng)[:, :rank].conj().T
        columns = (output * np.linspace(0.15, 0.95, rank)) @ source
        mixed_observables(columns, modes, d)
        spectrum = np.zeros(rank)
        spectrum[:rank - 1], spectrum[-1] = 1, 0.4
        cells = np.eye(modes * d)[:, :rank]
        columns = (cells * np.sqrt(spectrum)) @ source
        _, _, q, limit = mixed_observables(columns, modes, d)
        assert abs(q - limit) < 1e-11
    eigenvalues, basis = np.linalg.eigh(np.eye(10) - np.ones((10, 10)) / 10)
    columns = basis[:, eigenvalues > 0.5].conj().T
    p, visibility, q, limit = mixed_observables(columns, modes=1, residual=9)
    assert np.max(abs(p - 0.9)) < 1e-12 and abs(visibility - 1) < 1e-12
    assert abs(q - 81) < 1e-11 and abs(q - limit) < 1e-11
    print("Mixed-photon tests for d=1..4, eight contractions. Nine residual dimensions give V=1 at p=0.9.")


def run():
    spectra = ([0, 0, 0], [1, 1, 1], [0, 0, 1], [0, 0, 0.5, 1],
               [0.01, 0.03, 0.15, 0.28, 0.66, 0.93], [0, 0.2, 0.2, 0.8, 1],
               [0, 1, 1, 1, 1, 1, 1, 1, 1, 1])
    rng = np.random.default_rng(1555)
    largest_error = 0.0
    for spectrum in spectra:
        for complex_basis in (False, True):
            change = rotation(len(spectrum), complex_basis, rng)
            h, g, loss, expected = physical_system(spectrum, change)
            assert np.linalg.norm(h - h.conj().T) < 1e-12
            if not complex_basis:
                assert np.max(np.abs(np.diag(h))) < 1e-12
            actual = integrate(h, g, loss, step=0.005, duration=100.0)
            error = np.linalg.norm(actual - expected, ord=2)
            largest_error = max(largest_error, error)
            if len(spectrum) == 10 and not complex_basis:
                coarse = integrate(h, g, loss, step=0.01, duration=100.0)
                coarse_error = np.linalg.norm(coarse - expected, ord=2)
                assert 12 < coarse_error / error < 20
                print("Ten-site step refinement, error at 0.01 and 0.005: %.3e, %.3e." % (coarse_error, error))
    print("Direct propagation of 14 real/complex passive arrays, including zero, unit and repeated eigenvalues.")
    print("Largest collection-matrix error (operator norm): %.3e" % largest_error)
    assert largest_error < 1e-8

    # A bright shared channel plus ten independent loss channels, specified without the synthesis formula.
    n = 10
    h = np.zeros((n, n), dtype=complex)
    g = np.ones(n)
    loss = np.eye(n) / 3
    actual = integrate(h, g, loss, step=0.0025, duration=12.0)
    expected = np.full((n, n), 9 / 91)
    assert np.linalg.norm(actual - expected, ord=2) < 1e-8
    visibility = abs(actual[0, 1]) ** 2 / (actual[0, 0].real * actual[1, 1].real)
    assert abs(visibility - 1) < 1e-12
    print("Integrated common bright-channel probability %.10f, visibility %.10f." % (actual[0, 0].real, visibility))

    # Changing only the guided coupling changes the predicted collection matrix, while keeping the model passive.
    perturbed = integrate(h, g * 0.8, loss, step=0.0025, duration=12.0)
    mismatch = np.linalg.norm(perturbed - expected, ord=2)
    assert mismatch > 0.005
    print("Perturbed coupling detected, collection-matrix discrepancy %.3e." % mismatch)
    residual_tests(rng)


if __name__ == "__main__":
    run()
