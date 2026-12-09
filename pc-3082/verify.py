"""Reproduce the scalar schedule, single-spin loop identity and W-star checks."""
from fractions import Fraction
from math import acos, asin, isqrt, log2, pi, sin, sqrt

import numpy as np
import sympy as sp


def angles(k, r):
    eta = sin(pi / (2 * r))
    assert k * eta <= 1 + 1e-14
    return asin(min(1., sqrt(k * eta))), asin(sqrt(eta / k))


def exact_loop():
    # Multiply symbolic SU(2) matrices in the unrotated frame. Replacing
    # cosine squares with 1-sine^2 is exact on the two unit circles.
    ca, sa, cb, sb = sp.symbols("c_a s_a c_b s_b", real=True)
    x = sp.Matrix([[0, 1], [1, 0]])
    y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    ra = ca * sp.eye(2) - sp.I * sa * x
    rb = cb * sp.eye(2) - sp.I * sb * y
    product = ra * rb * ra.conjugate().T * rb.conjugate().T
    trace = sp.expand(sp.trace(product) / 2)
    assert sp.simplify(trace.subs(ca**2, 1-sa**2).subs(cb**2, 1-sb**2)
                       - (1 - 2*sa**2*sb**2)) == 0
    assert sp.simplify(ra.det().subs(ca**2, 1-sa**2)) == 1
    assert sp.simplify(rb.det().subs(cb**2, 1-sb**2)) == 1
    coeff = sp.kronecker_product(x, x) + sp.kronecker_product(y, y)
    coeff += sp.kronecker_product(x, y) - sp.kronecker_product(y, x)
    assert coeff[1, 2] == 2 + 2*sp.I and coeff[0, 3] == coeff[3, 0] == 0
    print("Symbolic SU(2) trace, unit determinants and W hopping coefficient: PASS")


def schedule(n):
    if n < 64:
        return 1, pi/4
    # floor(sqrt(n)/4) exactly, before rounding down to a power of two.
    K = 1 << ((isqrt(n)//4).bit_length()-1)
    pool = n - 2*K
    total = pi/(4*K)
    k = 1
    while k < K:
        r = pool // k
        assert k*r <= pool and r >= n/(4*k)
        a, b = angles(k, r)
        phase = 2 * asin(sin(a) * sin(b))
        assert abs(r*phase - pi) < 1e-11
        cost = 2*(a/k + b)
        assert cost <= 2*pi*sqrt(2*pi/n)*(1+1e-13)
        total += cost
        k *= 2
    assert total <= (2*pi*sqrt(2*pi)*log2(K) + 2*pi)/sqrt(n) + 1e-14
    return K, total


def star_checks():
    worst = 0.
    for n in range(3, 49):
        h = np.zeros((n, n), dtype=complex)
        h[1:, 0] = 2 + 2j
        h[0, 1:] = 2 - 2j
        w, u = np.linalg.eigh(h)
        t0 = acos(1/sqrt(n)) / (2*sqrt(2*(n-1)))
        state = u @ (np.exp(-1j*w*t0)*u[0].conjugate())
        assert abs(state[1]/state[0] - np.exp(-1j*pi/4)) < 1e-12
        diag = np.full(n, 3-n)
        diag[0] = n-1
        state *= np.exp(-1j*diag*pi/(8*(n-2)))
        err = np.linalg.norm(state/state[0] - np.ones(n))
        worst = max(worst, err)
        assert err < 1e-11
    print(f"W exact phase schedule tested at N=3..48; max amplitude-ratio residual {worst:.3g}")


def check_finite_speedup():
    # For this size each group receives exactly 4064/k bus spins. With
    # pi < 22/7, arcsin(x) <= x/sqrt(1-x^2) gives the squared cost below.
    pi_upper = Fraction(22, 7)
    pool, largest_k = 4064, 8
    worst_k_eta = pi_upper * largest_k**2 / (2*pool)
    cost_squared = 16 * pi_upper / (2*pool) / (1-worst_k_eta)
    assert cost_squared < Fraction(2, 25)**2
    total_upper = 4 * Fraction(2, 25) + pi_upper / 64
    assert total_upper < Fraction(37, 100) < Fraction(3, 8)
    print("N=4096: rational inequalities certify time < 0.37 < pi/8")


if __name__ == "__main__":
    exact_loop()
    sizes = sorted(set(range(64,4097)) | {2**m+d for m in range(12,41)
                                          for d in (-1,0,1)})
    for n in sizes:
        schedule(n)
    print(f"GHZ phase/resource/time inequalities: {len(sizes)} sizes, through N={max(sizes)}")
    print("N  copied-block size  GHZ schedule duration")
    for n in (64,256,1024,4096,65536,1048576,16777216):
        K, t = schedule(n)
        print(n, K, format(t, '.10f'))
    check_finite_speedup()
    star_checks()
