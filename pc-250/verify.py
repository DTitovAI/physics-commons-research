"""Interval certificates for the finite-length bound and a dense small-block cross-check."""
from math import comb, log2

import numpy as np
from flint import arb, ctx


def exponent_coefficients(q, t):
    a = 1 - 2*q
    b = 2*(q*(1-q)).sqrt()
    bob = (1-a*a*t*t).sqrt()
    eve = 1 - b*b*t*t/(1 + b*(1-t*t).sqrt())
    return bob, eve


def root_sign(q):
    b = 2*(q*(1-q)).sqrt()
    return 1+b-3*b*b-b**3


def finite_certificates():
    ctx.prec = 192
    lower = arb("0.13115101070766")
    upper = arb("0.13115101070767")
    assert root_sign(lower) > 0 and root_sign(upper) < 0
    print("q* between 0.13115101070766 and 0.13115101070767")
    for q, t, m in [
        ("0.13", "0.2978", 2**18),
        ("0.131", "0.1102", 2**24),
        ("0.1311", "0.0642", 2**27),
        ("0.13115", "0.009", 2**39),
    ]:
        bob, eve = exponent_coefficients(arb(q), arb(t))
        margin = m*(eve/bob).log() - (2*(m+1)*(1+arb(2).log()-m*bob.log())).log()
        assert margin > 0
        print(f"q={q} t={t} m={m} certified log-margin {margin.str(18)}")


def entropy(probabilities):
    return -sum(p*log2(p) for p in probabilities if p > 0)


def product_state(state, m):
    result = np.ones((1, 1))
    for _ in range(m):
        result = np.kron(result, state)
    return result


def dense_cross_check():
    for q in (0.04, 0.13, 0.2):
        for eta in (0.1, 0.35, 0.46):
            t = 1 - 2*eta
            bob, eve = map(float, exponent_coefficients(arb(q), arb(t)))
            x = t*(q*(1-q))**0.5
            plus = np.array([[1-q, x], [x, q]])
            minus = np.array([[1-q, -x], [-x, q]])
            def sqrt_matrix(matrix):
                values, vectors = np.linalg.eigh(matrix)
                return (vectors*np.sqrt(values))@vectors.T
            assert abs(np.trace(sqrt_matrix(plus)@sqrt_matrix(minus))-eve) < 1e-13
            e = (1 - (1-2*q)*t)/2
            for m in (2, 4, 6):
                rho, sigma = product_state(plus, m), product_state(minus, m)
                pe_e = 0.5 - 0.25*np.abs(np.linalg.eigvalsh(rho-sigma)).sum()
                h_e = 1 + m*entropy(np.linalg.eigvalsh(plus)) - entropy(np.linalg.eigvalsh((rho+sigma)/2))
                pe_b = h_b = 0.0
                for j in range(m+1):
                    p0, p1 = e**j*(1-e)**(m-j), e**(m-j)*(1-e)**j
                    weight = comb(m, j)/2
                    pe_b += weight*min(p0, p1)
                    h_b += weight*(p0+p1)*entropy([p0/(p0+p1),p1/(p0+p1)])
                assert pe_e + 1e-13 >= eve**m/(4*(m+1))
                assert pe_b <= bob**m/2 + 1e-13
                assert h_e + 1e-12 >= -log2(1-pe_e)
                assert h_b <= entropy([pe_b,1-pe_b]) + 1e-12
    print("27 independent dense matrix / binomial comparisons passed")


if __name__ == "__main__":
    finite_certificates()
    dense_cross_check()
