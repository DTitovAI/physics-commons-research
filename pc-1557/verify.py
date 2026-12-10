"""Rational finite certificate and independent Fock-space checks of the loss bounds."""
from fractions import Fraction as Q
from math import comb, exp, sqrt

import numpy as np


def exp_minus_interval(x):
    """Enclose exp(-x) by fractions, using e > 2 or an alternating series."""
    assert x >= 0
    if x >= 32:
        return Q(0), Q(1, 2**int(x))
    scale = 1
    while x > 1:
        x /= 2
        scale *= 2
    term = total = Q(1)
    for j in range(1, 19):
        term *= -x/j
        total += term
    lower = total - term*x/19
    return lower**scale, total**scale


def certified_bounds(eta, intensity):
    q = 1 - eta
    s0, s1 = exp_minus_interval(2*intensity)
    h0, h1 = exp_minus_interval(2*q*intensity/eta)
    _, k1 = exp_minus_interval(2*q*intensity/(1+q))
    _, eb = exp_minus_interval(2*intensity/(1+q))
    _, ed = exp_minus_interval(2*eta**2*intensity/(1+q)**3)
    lower = (1+s0)*(1+h0)/(2*(1+s1*h1))
    upper = min(Q(1), (1+eb+k1*(1+ed))/(2*(1+s0)))
    return lower, upper


def coherent_vector(alpha, nmax):
    v = np.empty(nmax+1, dtype=complex)
    v[0] = exp(-abs(alpha)**2/2)
    for n in range(nmax):
        v[n+1] = v[n]*alpha/sqrt(n+1)
    return v


def gram(locations):
    x = np.asarray(locations).reshape(len(locations), -1)
    norms = np.sum(abs(x)**2, axis=1)
    return np.exp(x.conj() @ x.T - (norms[:, None]+norms[None, :])/2)


def adjoint_fock(eta, psi):
    # Direct binomial beam-splitter Kraus operators, compressed to this input cutoff.
    nmax = len(psi)-1
    q = 1-eta
    basis = np.zeros((nmax+1, nmax+1), dtype=complex)
    for n in range(nmax+1):
        for j in range(n+1):
            basis[n, j] = sqrt(comb(n, j)*q**j*eta**(n-j))*psi[n-j]
    return basis @ basis.conj().T


def finite_check(intensity, eta, locations, weights, nmax):
    locations = np.array(locations, dtype=complex)
    weights = np.array(weights, dtype=complex)
    weights /= np.linalg.norm(weights)
    centers = sqrt(intensity)*locations
    psi = sum(c*coherent_vector(a, nmax) for c, a in zip(weights, centers))
    psi /= sqrt((weights.conj() @ gram(centers) @ weights).real)
    effect = adjoint_fock(eta, psi)
    opt = np.linalg.eigvalsh(effect)[-1]
    b = centers/sqrt(eta)
    # A direct trial, using the actual environment overlaps before taking a limit.
    env = gram(sqrt(1-eta)*b)
    cross = gram(centers) @ weights
    cross /= sqrt((weights.conj() @ gram(centers) @ weights).real)
    trial_matrix = cross[:, None] * cross.conj()[None, :] * env
    limit = weights[:, None]*weights.conj()[None, :]*gram(sqrt((1-eta)*intensity)*locations)
    values, eigenvectors = np.linalg.eigh(limit)
    v = eigenvectors[:, -1]
    norm = (v.conj() @ gram(b) @ v).real
    trial = (v.conj() @ trial_matrix @ v).real/norm
    state = sum(c*coherent_vector(a, nmax) for c, a in zip(v, b))/sqrt(norm)
    np.testing.assert_allclose((state.conj() @ effect @ state).real, trial, atol=4e-9, rtol=0)
    assert opt + 4e-9 >= trial
    return opt, trial, values[-1], norm/len(v)


def two_mode_check():
    # Truncate two small modes separately and keep their occupation indices explicit.
    eta = 0.72
    nmax = 13
    centers = np.array([[0.3+0.4j, -0.4j], [-0.5+0.1j, 0.2], [0.6j, 0.35-0.2j]])
    weights = np.array([1, 0.6-0.3j, -0.4j])
    weights /= sqrt((weights.conj() @ gram(centers) @ weights).real)

    def fock(a):
        return np.outer(coherent_vector(a[0], nmax), coherent_vector(a[1], nmax))

    psi = sum(c*fock(a) for c,a in zip(weights, centers))
    initial = [fock(a/sqrt(eta)) for a in centers]
    overlaps = np.zeros((len(weights), (nmax+1)**2), dtype=complex)
    single = []
    for j in range(nmax+1):
        kraus = np.zeros((nmax+1, nmax+1))
        for n in range(j, nmax+1):
            kraus[n-j,n] = sqrt(comb(n,j)*eta**(n-j)*(1-eta)**j)
        single.append(kraus)
    for i, phi in enumerate(initial):
        for j, left in enumerate(single):
            for k, right in enumerate(single):
                overlaps[i, j*(nmax+1)+k] = np.vdot(psi,left @ phi @ right.T)
    cross = gram(centers) @ weights
    expected = cross[:,None]*cross.conj()[None,:]*gram(sqrt((1-eta)/eta)*centers)
    np.testing.assert_allclose(overlaps.conj() @ overlaps.T, expected, atol=1e-11, rtol=0)


if __name__ == "__main__":
    weak = certified_bounds(Q(998883, 10**6), Q(100))
    strong = certified_bounds(Q(998886, 10**6), Q(100))
    assert weak[1] < Q(899998, 10**6)
    assert strong[0] > Q(900037, 10**6)
    print("Rational certificate for the 90% fidelity threshold: 99.8883% to 99.8886%.")
    for eta in (Q(99, 100), Q(998883, 10**6), Q(998886, 10**6)):
        lo, hi = certified_bounds(eta, Q(100))
        optimum, trial, _, _ = finite_check(100, float(eta), [-1,1], [1,1], 190)
        assert float(lo) - 5e-9 <= optimum <= float(hi) + 5e-9
        print(f"eta={float(eta):.6f}  lower={float(lo):.9f}  finite input optimum="
              f"{optimum:.9f}  upper={float(hi):.9f}  trial={trial:.9f}")
    for intensity in (15, 60, 100):
        optimum, trial, critical, herald = finite_check(
            intensity, 1-0.3/intensity, [-1, 0, 1], [1, 0.75j, -0.9], 190)
        assert abs(optimum-critical) < 0.03
        print(f"Three branches, a^2={intensity}: finite input optimum={optimum:.8f}, "
              f"trial={trial:.8f}, limiting optimum={critical:.8f}, herald={herald:.8f}")
    optimum, trial, critical, herald = finite_check(100, 0.98, [1,1j,-1,-1j], [1]*4, 190)
    assert abs(critical-0.3069511026807048) < 1e-12
    assert abs(optimum-critical) < 0.004
    print(f"Four phases: finite input optimum={optimum:.8f}, trial={trial:.8f}, "
          f"limiting optimum={critical:.8f}, herald={herald:.8f}")
    two_mode_check()
    print("Two-mode complex coherent-state compression agrees with independent binomial Kraus sums.")
