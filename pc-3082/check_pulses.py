"""Full state-vector verification using physically allowed pair and one-site terms."""
from math import acos, asin, cos, pi, sin, sqrt
from functools import reduce

import numpy as np


I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1., -1.]).astype(complex)
ZERO = np.array([1., 0.], dtype=complex)
PLUS_Y = np.array([1., 1j])/sqrt(2)


def rot(axis, t):
    return cos(t)*I - 1j*sin(t)*axis


def basis_with_first(vector):
    p, q = vector / np.linalg.norm(vector)
    return np.array([[p, -q.conjugate()], [q, p.conjugate()]])


def directions(k, r):
    s = sin(pi/(2*r))
    a, b = asin(sqrt(min(1., k*s))), asin(sqrt(s/k))
    loop = rot(X, a) @ rot(Y, b) @ rot(X, -a) @ rot(Y, -b)
    _, vecs = np.linalg.eig(loop)
    v = basis_with_first(PLUS_Y) @ basis_with_first(vecs[:, 0]).conjugate().T
    p = v @ X @ v.conjugate().T
    q = v @ Y @ v.conjugate().T
    assert np.linalg.norm(p@q+q@p) < 1e-12
    return a, b, p, q


def on_site(state, axis, site):
    view = state.reshape(2**site, 2, -1)
    return np.einsum("ab,xby->xay", axis, view).ravel()


def step(state, terms, t, dense):
    # All terms in each individual pulse commute. First check uses a dense
    # sum and eigensolver. The large checks exponentiate its Pauli products.
    if dense:
        n = state.size.bit_length() - 1
        h = np.zeros((state.size, state.size), dtype=complex)
        for weight, local in terms:
            factors = [I]*n
            for site, axis in local:
                factors[site] = axis
            h += weight*reduce(np.kron, factors)
        assert np.allclose(h, h.conjugate().T)
        w, u = np.linalg.eigh(h)
        return u @ (np.exp(-1j*t*w)*(u.conjugate().T @ state))
    for weight, local in terms:
        applied = state
        for site, axis in local:
            applied = on_site(applied, axis, site)
        state = cos(weight*t)*state - 1j*sin(weight*t)*applied
    return state


def trial(n, K, dense=False, perturb=False, seed=(1/sqrt(2), 1/sqrt(2))):
    # Smaller test layouts deliberately use a larger seed block than the
    # conservative asymptotic schedule, to exercise multiple doubling stages.
    assert K & (K-1) == 0 and n > 2*K
    initial = np.array([seed[0], seed[1]*1j**(-(n-K))])
    state = reduce(np.kron, [initial]+[ZERO]*(K-1)+[PLUS_Y]*(n-K))
    k = 1
    while k < K:
        pool = n-2*K
        r = pool // k
        assert k*sin(pi/(2*r)) <= 1 + 1e-14
        a, b, p, q = directions(k,r)
        terms_a, terms_b = [], []
        for j in range(k):
            for v in range(2*K+j*r, 2*K+(j+1)*r):
                for c in range(k):
                    terms_a.append((0.5, [(K+c, Y), (v, p)]))
                    terms_a.append((-0.5, [(c, Z), (v, p)]))
                terms_b.append((0.5, [(v, q)]))
                terms_b.append((-0.5, [(k+j, X), (v, q)]))
        state = step(state, terms_b, -b, dense)
        state = step(state, terms_a, -a/k, dense)
        state = step(state, terms_b, b*(1.17 if perturb and k==1 else 1), dense)
        state = step(state, terms_a, a/k, dense)
        k *= 2
    final = [(1., [(c,Z),(t,X)]) for c in range(K) for t in range(K,n)]
    state = step(state, final, pi/(4*K), dense)
    target = np.zeros_like(state)
    target[0], target[-1] = seed
    return np.linalg.norm(state - target)


def full_w_pulses(n):
    """Build both Hamiltonians from Pauli pairs on the full register."""
    dimension = 1 << n
    hop = np.zeros((dimension, dimension), dtype=complex)
    phase = np.zeros_like(hop)
    for j in range(1, n):
        for left, right, weight, matrix in [
            (X, X, 1, hop), (Y, Y, 1, hop),
            (X, Y, 1, hop), (Y, X, -1, hop), (Z, Z, -1, phase),
        ]:
            factors = [I] * n
            factors[0], factors[j] = left, right
            matrix += weight * reduce(np.kron, factors)
    sector = np.array([1 << j for j in range(n)])
    outside = np.setdiff1d(np.arange(dimension), sector)
    state = np.zeros(dimension, dtype=complex)
    state[1 << (n-1)] = 1
    t0 = acos(1/sqrt(n)) / (2*sqrt(2*(n-1)))
    for h, t in [(hop, t0), (phase, pi/(8*(n-2)))]:
        assert np.max(np.abs(h[np.ix_(outside, sector)])) == 0
        assert np.array_equal(h, h.conjugate().T)
        eig, u = np.linalg.eigh(h)
        state = u @ (np.exp(-1j*t*eig) * (u.conjugate().T @ state))
    expected = np.zeros_like(state)
    expected[sector] = np.exp(-1j*(n-1)*pi/(8*(n-2))) / sqrt(n)
    err = np.linalg.norm(state - expected)
    assert err < 1e-12
    return err


if __name__ == "__main__":
    for n, K, dense in [(6, 2, True), (7, 2, True), (9, 2, False), (16, 4, False)]:
        err = trial(n, K, dense)
        print(f"full GHZ pulse trajectory N={n}, K={K}, dense={dense}: vector residual {err:.3g}")
        assert err < 2e-11
    seed = (sqrt(0.31), np.exp(0.71j)*sqrt(0.69))
    err = trial(9,2,False,False,seed)
    assert err < 1e-11
    print(f"complex superposition including its relative phase: residual {err:.3g}")
    err = trial(7,2,False,True)
    assert err > 1e-3
    print(f"intentionally mistimed pulse detected: vector residual {err:.3g}")
    err = max(full_w_pulses(n) for n in range(3, 8))
    print(f"full W Pauli Hamiltonians N=3..7: maximum vector residual {err:.3g}")
