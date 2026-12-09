"""Exact finite checks for the analytic results. Requires only Python's standard library."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb, factorial


def envelope(profile):
    total = sum(profile)
    whole = int(total)
    diagonal = sum(p * p for p in profile)
    denominator = total * total - diagonal
    if not denominator:
        raise ValueError("visibility requires two positive-efficiency sites")
    return (whole + (total - whole) ** 2 - diagonal) / denominator


def measured(gram):
    profile = [row[i] for i, row in enumerate(gram)]
    numerator = sum(x * x for i, row in enumerate(gram) for j, x in enumerate(row) if i != j)
    denominator = sum(p * q for i, p in enumerate(profile) for j, q in enumerate(profile) if i != j)
    return numerator / denominator


def discrete_spectra():
    count = 0
    for n in range(2, 8):
        best = {}
        for entries in combinations_with_replacement(range(9), n):
            count += 1
            total = sum(entries)
            squares = sum(x * x for x in entries)
            best[total] = max(best.get(total, 0), squares)
        for k in range(8 * n + 1):
            q, r = divmod(k, 8)
            assert best[k] == 64 * q + r * r
    return count


def examples():
    simplex = [[F(i == j) - F(1, 10) for j in range(10)] for i in range(10)]
    assert measured(simplex) == envelope([F(9, 10)] * 10) == F(1, 81)
    for i in range(10):
        for j in range(10):
            assert sum(simplex[i][k] * simplex[k][j] for k in range(10)) == simplex[i][j]
    hadamard = ((1, 1, 1, 1), (1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1))
    gram = [[F(a[0] * b[0], 4) + F(a[1] * b[1], 8) for b in hadamard] for a in hadamard]
    assert all(gram[i][i] == F(3, 8) for i in range(4))
    assert measured(gram) == envelope([F(3, 8)] * 4) == F(11, 27)
    unequal = [F(1), F(1, 2), F(1, 4)]
    pair_weights = unequal[0] * unequal[1] + unequal[0] * unequal[2] + unequal[1] * unequal[2]
    assert unequal[1] * unequal[2] / pair_weights == envelope(unequal) == F(1, 7)
    assert envelope([F(1, 12)] * 12) == 1 and envelope([F(1)] * 12) == 0
    assert envelope([F(0), F(1, 3), F(1, 2)]) == 1
    kappa = F(1, 9)
    assert 1 / (1 + kappa) == F(9, 10) and 1 / (10 + kappa) == F(9, 91)
    total = F(9)
    limits = []
    for d in range(1, 10):
        a = int(total / d)
        limits.append((a * d**2 + (total - a * d)**2) / total**2)
    assert max(limits[:8]) == F(65, 81) and limits[8] == 1


def loss_and_lyapunov():
    # Use exact rational square roots for selected eigenvalues.
    g = [F(1, 7), F(2, 7), F(1, 2), F(1, 2), F(3, 4), F(1)]
    lam = [x * x for x in g]
    h = [1 / x - 1 for x in lam] + [0]
    n = len(g)
    a = [[F(0) for _ in g] for _ in g]
    for i in range(n):
        a[i][i] = F(-1, 2)
        for j in range(i):
            a[i][j] = -g[j] / g[i]
    for i in range(n):
        for j in range(n):
            assert a[j][i] * lam[j] + lam[i] * a[i][j] == -g[i] * g[j]
            r = -a[i][j] - a[j][i] - g[i] * g[j]
            assert r == g[i] * g[j] * min(h[i], h[j])
            differences = [h[k] - h[k + 1] for k in range(max(i, j), n)]
            assert all(x >= 0 for x in differences)
            assert r == g[i] * g[j] * sum(differences)


def laguerre_from_generator(n):
    # Repeated right multiplication of the output row by the strictly lower triangular part.
    row = [1] * n
    polynomials = [[] for _ in row]
    for k in range(n):
        for i, entry in enumerate(row):
            expected = (-1) ** k * comb(n - 1 - i, k) if k < n - i else 0
            assert entry == expected
            polynomials[i].append(F(entry, factorial(k)))
        row = [-sum(row[i + 1:]) for i in range(n)]
    assert not any(row)
    for i in range(n):
        for j in range(n):
            # Integral of t^d exp(-t) from zero to infinity equals d!.
            integral = sum(c * d * factorial(k + l)
                           for k, c in enumerate(polynomials[i]) if c
                           for l, d in enumerate(polynomials[j]) if d)
            assert integral == (i == j)


if __name__ == "__main__":
    print("Packed spectra on the eighths grid, dimensions 2 through 7:", discrete_spectra())
    examples()
    print("Conditional visibility, exact: 1/81, 11/27, 1/7. Initial and integrated fractions: 9/10, 9/91.")
    print("Mixed-photon equal-efficiency witness: at most 65/81 for residual dimension up to eight.")
    loss_and_lyapunov()
    print("Exact loss factor and Lyapunov identity checked entrywise on six eigenmodes.")
    laguerre_from_generator(16)
    print("All 256 pulse inner products through degree 15 verified by exact integration.")
