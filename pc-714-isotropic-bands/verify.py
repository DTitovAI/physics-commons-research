"""Finite exact checks for the PC-714 manuscripts, Python 3.9+ standard library.
They do not solve Navier-Stokes, certify the imported unstable mode or test convergence.
"""
from fractions import Fraction as F
from itertools import product
from math import prod


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def shells():
    bits = list(product(range(2), repeat=3))
    W = [[(-1)**dot(i, j) for i in bits] for j in bits]
    for i, j in product(range(8), repeat=2):
        assert dot(W[i], W[j]) == 8*(i == j)
    mask = {j: int(not any(j)) for j in bits}
    for b in bits:
        same = all(mask[j] == mask[tuple(u ^ v for u, v in zip(j, b))] for j in bits)
        assert same == (not any(b))
    for k in product(range(4), repeat=3):
        assert dot(k, k) % 4 == sum(x % 2 for x in k)
        assert (dot(k, k) % 4 == 0) == all(x % 2 == 0 for x in k)
    print("OK: all 64 residues, 8 shifts of a single label, 8x8 character orthogonality")


def filter_control():
    # Two zero-mean real trigonometric polynomials. This tests the Fourier
    # accounting of a shell, not a branch parameter or a Navier-Stokes solution.
    even = {(2, 0, 0): (0, 1, 2), (-2, 0, 0): (0, 1, 2)}
    odd = {(1, 1, 1): (1, -1, 0), (-1, -1, -1): (1, -1, 0)}
    sample = {**even, **odd}
    for k, v in sample.items():
        assert dot(k, v) == 0
        assert sample[tuple(-a for a in k)] == v
    def shell(field, n):
        return sum((F(dot(v, v), 2) for k, v in field.items()
                    if abs(dot(k, k)-n) < F(1, 3)), F(0))
    assert shell(even, 3) == 0 and shell(sample, 3) == 2
    assert shell(even, 4) == shell(sample, 4) == 5
    print("OK: synthetic divergence-free pair, shell 3 energies 0 and 2, shell 4 unchanged")


def basis(nodes, z):
    return [prod((z-b)/(a-b) for b in nodes if b != a) for a in nodes]


def interpolation():
    checked = 0
    for n in range(2, 13):
        x = [F(i, 17*(n+1)) for i in range(n+1)]
        y = [F(i*10**60, n+1) for i in range(n+1)]
        lx = basis(x, 1)
        dy = [a-b for a, b in zip(basis(y, 1), basis(y, 0))]
        c = [(i, j, a*b) for i, a in enumerate(lx) for j, b in enumerate(dy)]
        mass = sum(max(v, 0) for i, j, v in c)
        assert mass == sum(max(-v, 0) for i, j, v in c)
        assert 0 < mass < F(1, 10**20)
        # The tensor identity also covers more than the required total degree n.
        for k, l in product(range(n+1), repeat=2):
            assert dot(lx, [u**k for u in x])*dot(dy, [v**l for v in y]) == (l > 0)
            checked += 1
        # Signed mixture convention, including the two endpoint atoms.
        for k in range(n+1):
            f = lambda a, b: (F(13, 7)*a-F(17, 6)*b+2)**k
            left = f(1, 1) + sum(-v*f(x[i], y[j]) for i, j, v in c if v < 0)
            right = f(1, 0) + sum(v*f(x[i], y[j]) for i, j, v in c if v > 0)
            assert left/(1+mass) == right/(1+mass)
    print("OK: orders 2..12,", checked, "tensor monomials and signed probability checks")


def divergence_control():
    # Exact finite-volume analogue of the telescoping coordinate primitives
    # in smooth.md. Fluxes vanish at both ends of every coordinate line.
    size = 7
    I = range(size)
    idx = list(product(I, repeat=3))
    g = {(i, j, k): F(i**2-j*k+3*k-16, 7) for i, j, k in idx}
    g[2, 2, 2] -= sum(g.values())
    b = [F(v, 16) for v in (0, 1, 3, 8, 3, 1, 0)]
    g1 = {(j, k): sum(g[i, j, k] for i in I) for j, k in product(I, repeat=2)}
    g2 = {k: sum(g1[j, k] for j in I) for k in I}
    src = {(i, j, k): (g[i, j, k]-b[i]*g1[j, k],
                        b[i]*(g1[j, k]-b[j]*g2[k]),
                        b[i]*b[j]*g2[k]) for i, j, k in idx}
    div = dict.fromkeys(idx, F(0))
    for axis, j, k in product(range(3), I, I):
        flux = F(0)
        for i in I:
            key = [(i, j, k), (j, i, k), (j, k, i)][axis]
            old = flux
            flux += src[key][axis]
            div[key] += flux-old
        assert flux == 0
    assert div == g
    print("OK: compact divergence correction on 343 cells with 147 zero net line fluxes")


def margins():
    # Fractions with the common Poisson factor 1/e removed.
    assert F(1, 27)*F(1, 4)**3 == F(1, 1728)
    assert F(3, 4)/(1+F(1, 4))-F(1, 8) > F(1, 4)
    assert 3*F(1, 2)**2 < 1
    assert 32 - 3 - 2 == 27 and F(9, 10)-F(3, 4) == F(3, 20)
    assert (2*2+1)**3 == 125 and 3*F(1, 2)**2 < 1
    # Count lattice cells on each max-norm ring and check a summable majorant.
    for n in range(1, 1001):
        count = (2*n+1)**3-(2*n-1)**3
        assert count == 24*n*n+2 <= 26*n*n
        assert F(count, (1+n)**4) <= 26*(F(1, n)-F(1, n+1))
    print("OK: block fractions, gap margin, cutoff distances and 1000 ring bounds")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    for test in (shells, filter_control, interpolation, divergence_control, margins):
        test()
    print("All finite checks passed. Analytic claims require mathematical review.")
