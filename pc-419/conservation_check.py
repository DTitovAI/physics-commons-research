"""Floating-point cross-check using excitation loss, without tilted generators."""
import json

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply


def generator(modes, coupling, detuning=0.0):
    # Tensor product basis |g,n>, |e,n>.
    down = sparse.diags(np.sqrt(np.arange(1, modes)), 1, shape=(modes, modes))
    atom_down = sparse.csr_matrix([[0, 1], [0, 0]])
    H = coupling * (sparse.kron(atom_down, down.T) + sparse.kron(atom_down.T, down))
    H += detuning * sparse.kron(atom_down.T @ atom_down, sparse.eye(modes))
    L = sparse.kron(sparse.eye(2), down)
    nl = L.T @ L
    I = sparse.eye(2 * modes)
    construct = sparse.kron
    liouvillian = (-1j * (construct(I, H) - construct(H.T, I))
                   + construct(L.conjugate(), L)
                   - (construct(I, nl) + construct(nl.T, I)) / 2).tocsr()
    size = 2 * modes
    diag = np.arange(size) * (size + 1)
    total = np.concatenate([np.arange(modes), np.arange(1, modes + 1)])
    return liouvillian, size, diag, total


def verify(M):
    modes = M + 2  # one additional photon level for atomic emission
    liouvillian, size, diag, total = generator(modes, 1.0)
    ns = np.arange(M + 1)
    w = 2.**(-ns - 1)
    original = ns + 1
    imix = np.zeros((size**2, 2))
    imix[diag[modes + ns], 0] = w
    imix[diag[modes + ns], 1] = w * original
    out = expm_multiply(liouvillian, imix)
    pop, weighted_pop = out[diag].real.T
    assert np.max(abs(out[diag].imag)) < 1e-12
    assert abs(sum(pop) - sum(w)) < 1e-13
    assert abs(sum(weighted_pop) - np.dot(w, original)) < 1e-13
    mu = np.dot(w, original) - np.dot(total, pop)
    s2 = np.dot(w, original**2) - 2 * np.dot(total, weighted_pop) + np.dot(total**2, pop)
    return {'cutoff': M, 'retained_mean': float(mu), 'retained_second_moment': float(s2),
            'relative_variance_from_unnormalized_moments': float(s2 / mu**2 - 1)}


def check_binomial_order():
    from scipy.stats import binom

    M = 7
    modes = M + 1
    count = 0
    for coupling, detuning in [(0, 0), (0.35, 0.7), (1, 0), (4, -1.5)]:
        operator, size, diag, charges = generator(modes, coupling, detuning)
        inputs = np.zeros((size**2, 3 * M), dtype=complex)
        for m in range(1, M + 1):
            g, e = m, modes + m - 1
            a = 3 * (m - 1)
            inputs[diag[g], a] = inputs[diag[e], a + 1] = 1
            inputs[diag[g], a + 2] = inputs[diag[e], a + 2] = 0.5
            inputs[g + size * e, a + 2] = -0.5j
            inputs[e + size * g, a + 2] = 0.5j
        for t in (0.15, 0.8, 1.0, 3.0):
            pop = expm_multiply(t * operator, inputs)[diag].real
            assert np.max(abs(pop.sum(axis=0) - 1)) < 2e-13
            prob = -np.expm1(-t)
            for m in range(1, M + 1):
                for k in range(1, m + 1):
                    survival = pop[charges <= m - k, 3*(m-1):3*m].sum(axis=0)
                    lo, hi = binom.sf(k - 1, m - 1, prob), binom.sf(k - 1, m, prob)
                    assert np.all(survival >= lo - 2e-13) and np.all(survival <= hi + 2e-13)
                    if coupling == 0:
                        assert abs(survival[0] - hi) < 2e-13 and abs(survival[1] - lo) < 2e-13
                    count += survival.size
    return count


if __name__ == '__main__':
    output = verify(44)
    output['sector-tail comparisons'] = check_binomial_order()
    print(json.dumps(output, indent=2))
