"""Exact arithmetic for the two-qutrit rank-four noise bounds. Requires SymPy."""

import json
from itertools import combinations, product

import sympy as s


I = s.eye(9)
E = [I[:, j] for j in range(9)]
PAIRS = list(combinations(range(3), 2))
ALPHA = (s.sqrt(17) - 1) / 4
T_STAR = (s.sqrt(17) + 1) / 4
T = s.Rational(16, 15)
H = s.Rational(33, 16)
C = s.Rational(9, 16)
U = s.Rational(1, 5)
V = s.Rational(1, 96)


def equal(left, right):
    assert s.simplify(left - right) == 0, (left, right)


def positive(x):
    assert s.simplify(x).is_positive is True, x


def nonnegative(x):
    assert s.simplify(x).is_nonnegative is True, x


def at(i, j):
    return 3 * i + j


def projector(*vectors):
    basis = s.Matrix.hstack(*vectors)
    return basis * (basis.H * basis).inv() * basis.H


def pt(matrix):
    return s.Matrix(9, 9, lambda m, n: matrix[at(m // 3, n % 3), at(n // 3, m % 3)])


def shared_sign(mask, phases, x):
    h = s.zeros(9)
    for i in range(3):
        h[at(i, i), at(i, i)] = x[i] ** 2
    for k, (i, j) in enumerate(PAIRS):
        a, b = (at(i, i), at(j, j)) if mask[k] else (at(i, j), at(j, i))
        h[a, b] = x[i] * x[j] * phases[k]
        h[b, a] = s.conjugate(h[a, b])
    return h


def edge_patterns():
    checks = 0
    for integers in [(8, 4, 1), (2, 2, 1), (4, 3, 0)]:
        x = s.Matrix(integers).normalized()
        for mask in product((False, True), repeat=3):
            for phases in [(1, 1, 1), (s.I, -1, -s.I), (1, s.I, 1)]:
                h = shared_sign(mask, phases, x)
                central = h.extract([0, 4, 8], [0, 4, 8])
                assert h.is_hermitian
                equal(h.trace(), 1)
                equal((h * h).trace(), 1)
                q2 = sum((x[i] * x[j]) ** 2 for k, (i, j) in enumerate(PAIRS) if not mask[k])
                equal((central * central).trace(), 1 - 2 * q2)
                for k, (i, j) in enumerate(PAIRS):
                    sub = central.extract([i, j], [i, j])
                    equal(sub.det(), 0 if mask[k] else (x[i] * x[j]) ** 2)
                if sum(mask) == 0:
                    values = sorted(h.eigenvals(multiple=True))
                    a, b, c = x
                    equal(-sum(values[:4]), a * b + a * c + b * c - c * c)
                if sum(mask) == 1:
                    assert central.is_positive_semidefinite
                checks += 1
    q, z = s.symbols("q z", real=True)
    equal(7 * ((3 * z + 1) ** 2 + 12 * q**2) / 4 - (3 * (z + q) + 1) ** 2,
          3 * (3 * z + 1 - 4 * q) ** 2 / 4)
    for bound in [1 / s.sqrt(2), (s.sqrt(7) - 1) / 3, s.Rational(1, 3)]:
        positive(ALPHA - bound)
    return checks


def endpoint():
    ratio = 2 * ALPHA - 1
    v = s.Matrix([1, 1, ratio])
    k = s.Matrix([[0, 1, 1], [1, 0, 1], [1, 1, -2]]) / 2
    assert (k * v - ALPHA * v).applyfunc(s.simplify).is_zero_matrix
    eig = {ALPHA, -s.Rational(1, 2), (-1 - s.sqrt(17)) / 4}
    assert set(k.eigenvals()) == eig
    equal(T_STAR * ALPHA, 1)
    p = [E[at(i, j)] - E[at(j, i)] for i, j in PAIRS]
    p0 = projector(*p, E[8])
    kernel = E[0] + E[4] + ratio * E[8]
    assert (pt(p0) * kernel + ALPHA * kernel).applyfunc(s.simplify).is_zero_matrix
    equal(9 / (9 + 4 * T_STAR), 9 * (10 - s.sqrt(17)) / 83)


def complex_pair_decomposition():
    vectors = [E[0] + E[4] + s.I * E[8]]
    for (i, j), phase in zip(PAIRS, [s.I, -1, -s.I]):
        vectors.append(E[at(i, j)] + phase * E[at(j, i)])
    p = projector(*vectors)
    assert p * p == p and p.trace() == 4
    state = I + T_STAR * p
    reconstructed = s.zeros(9)
    for i, j in PAIRS:
        ii, jj, ij, ji = at(i, i), at(j, j), at(i, j), at(j, i)
        edge = s.zeros(9)
        m = T_STAR / 2
        edge[ii, ii] = edge[jj, jj] = m
        for a, b in [(ij, ij), (ji, ji), (ii, jj), (jj, ii), (ij, ji), (ji, ij)]:
            edge[a, b] = state[a, b]
        for matrix in [edge, pt(edge)]:
            for ix in [[ii, jj], [ij, ji]]:
                block = matrix.extract(ix, ix)
                positive(block[0, 0])
                positive(block[1, 1])
                nonnegative(block.det())
        reconstructed += edge
    for i in range(3):
        unused = 1 - 2 * T_STAR / 3
        positive(unused)
        reconstructed[at(i, i), at(i, i)] += unused
    assert (reconstructed - state).applyfunc(s.simplify).is_zero_matrix


def frustrated_phase():
    """Singular comparison, positive-definite partial transpose, exact perturbation."""
    ratio = 2 * ALPHA - 1
    x = s.Matrix([1, 1, ratio])
    p = projector(E[8], *[E[at(i, j)] + E[at(j, i)] for i, j in PAIRS])
    state = I + T_STAR * p
    indices = [0, 4, 8]
    matched = pt(state).extract(indices, indices)
    comparison = 2 * s.diag(*matched.diagonal()) - matched
    assert (comparison * x).applyfunc(s.simplify).is_zero_matrix
    for k in [1, 2, 3]:
        positive(matched[:k, :k].det())
    jmat = 2 * s.eye(3) - s.ones(3)
    z = s.ones(3, 1)
    equal((z.T * jmat * z)[0], -3)
    v = s.Matrix([s.simplify(1 / x[i]) for i in range(3)])
    product_twirl = s.diag(*[v[i] ** 2 for i in range(3) for _ in range(3)])
    for i, j in PAIRS:
        ij, ji = at(i, j), at(j, i)
        product_twirl[ij, ji] = product_twirl[ji, ij] = v[i] * v[j]
    residual = state - product_twirl / 1000
    cx = s.zeros(3)
    for i in range(3):
        cx[i, i] = residual[at(i, i), at(i, i)]
    for i, j in PAIRS:
        off = residual[at(i, j), at(j, i)]
        positive(off)
        cx[i, j] = cx[j, i] = -off
    for k in [1, 2, 3]:
        positive(cx[:k, :k].det())
    for matrix in (residual, pt(residual)):
        for indices in [[0, 4, 8]] + [[at(i, j), at(j, i)] for i, j in PAIRS]:
            block = matrix.extract(indices, indices)
            for k in range(1, len(indices) + 1):
                positive(block[:k, :k].det())


def phi(a, b):
    return 8 * (a * b).trace() - a.trace() * b.trace()


def margin(r):
    return (s.Rational(151, 225) - 2 * U * s.Rational(71, 20)
            - 2 * V * (-1 + T * (8 * (r - 1) - 4))
            + U**2 * (s.Rational(313, 16) - 4 * (H - 1)**2 * (2 - r))
            + 2 * U * V * s.Rational(29, 4) + 7 * V**2)


def arbitrary_orientations():
    equal(9 / (9 + 4 * T), s.Rational(135, 199))
    positive(3 / (3 + s.sqrt(2)) - s.Rational(135, 199))
    equal(H, C + 2 * s.sqrt(C))
    positive(1 - U * H - V)
    equal(margin(0), -s.Rational(2113, 230400))
    equal(margin(2), -s.Rational(89, 25600))
    r = s.symbols("r")
    equal(margin(r), margin(0) + r * (margin(2) - margin(0)) / 2)
    overlaps = []
    for a, b in [(2, 3), (s.Rational(1, 3), s.Rational(1, 2))]:
        l_a = [E[0] + a * E[2], E[4] + b * E[5]]
        l_b = [E[0] + b * E[6], E[4] + a * E[7]]
        p = projector(*l_a, *l_b)
        rmat = I + T * p
        la, lb = projector(*l_a), projector(*l_b)
        n = projector(E[1], E[3])
        qi = projector(E[8])
        ta, tb = [I - qi + (H - 1) * l + (C - 1) * n for l in (la, lb)]
        r = (la * lb).trace()
        overlaps.append(r)
        avg = (ta + tb) / 2
        g = projector(E[0])
        nonnegative((p * g).trace() - (r - 1))
        equal(avg.trace(), s.Rational(37, 4))
        equal((p * avg).trace(), s.Rational(49, 8))
        equal(phi(ta, ta), s.Rational(313, 16))
        equal(phi(rmat, avg), s.Rational(71, 20))
        equal(phi(rmat, rmat), s.Rational(151, 225))
        equal(phi(avg, avg), s.Rational(313, 16) - 4 * (H - 1) ** 2 * (2 - r))
        bmat = rmat - U * avg - V * g
        nonnegative(margin(r) - phi(bmat, bmat))
        positive(-margin(r))
        assert bmat.is_positive_definite
    assert overlaps[0] < 1 < overlaps[1]
    return list(map(str, overlaps))


if __name__ == "__main__":
    patterns = edge_patterns()
    endpoint()
    complex_pair_decomposition()
    frustrated_phase()
    overlaps = arbitrary_orientations()
    print(json.dumps(dict(all_checks_passed=True, exact_edge_fixtures=patterns,
                          sharp_endpoint="9*(10-sqrt(17))/83", sharp_NPT_fixture=True,
                          complex_reconstruction=True, frustrated_phase_fixture=True,
                          uniform_noise="135/199", overlap_fixtures=overlaps,
                          affine_upper_margins=[str(margin(0)), str(margin(2))]), indent=2))
