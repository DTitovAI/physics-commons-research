"""Exact examples for the equal-negativity criterion (Python 3 and SymPy 1.14)."""

import json
from itertools import permutations, product

import sympy as sp
from sympy.solvers.simplex import InfeasibleLPError, lpmin


def negativity(matrix):
    return sum(abs(matrix[i, j]) for i in range(matrix.rows) for j in range(i))


def unit_phase(entry):
    return sp.simplify(entry / abs(entry))


def put_edge(matrix, i, j, value):
    matrix[i, j] = value
    matrix[j, i] = sp.conjugate(value)


def candidate_branches(source, target):
    """Find permitted permutations and the unit phases anchored at index zero."""
    d = source.rows
    for perm in permutations(range(d)):
        phases = {0: sp.S.One}
        queue = [0]
        consistent = True
        for i in queue:
            for j in range(d):
                if i == j or source[i, j] == 0:
                    continue
                target_entry = target[perm[j], perm[i]]
                if target_entry == 0:
                    consistent = False
                    break
                candidate = sp.simplify(phases[i] * unit_phase(target_entry)
                                        / unit_phase(source[j, i]))
                if j in phases and sp.simplify(phases[j] - candidate) != 0:
                    consistent = False
                    break
                if j not in phases:
                    phases[j] = candidate
                    queue.append(j)
            if not consistent:
                break
        if consistent and len(phases) == d:
            unitary = sp.zeros(d)
            for i, output in enumerate(perm):
                unitary[output, i] = phases[i]
            yield perm, unitary


def solve_equal_negativity_test(source, target):
    """Solve the theorem's weight system. The caller checks the graph hypotheses."""
    assert negativity(source) == negativity(target)
    branches = list(candidate_branches(source, target))
    if not branches:
        return [], None
    weights = sp.symbols(f'w:{len(branches)}')
    images = [unitary * source * unitary.H for _, unitary in branches]
    d = source.rows
    constraints = [sp.Eq(sum(weights), 1), *(weight >= 0 for weight in weights)]
    for i in range(d):
        for j in range(i, d):
            equation = sp.Eq(sum(w * abs(image[i, j]) for w, image in zip(weights, images)),
                             abs(target[i, j]))
            if equation == sp.false:
                return branches, None
            if equation != sp.true:
                constraints.append(equation)
    try:
        _, assignment = lpmin(0, constraints)
    except InfeasibleLPError:
        return branches, None
    values = [assignment.get(w, 0) for w in weights]
    assert min(values) >= 0 and sum(values) == 1
    assert sum((w * x for w, x in zip(values, images)), sp.zeros(d)) == target
    return branches, values


def cyclic_pair(m):
    d = 2 * m
    t = sp.Rational(1, 8 * m)
    source = sp.eye(d) / d
    target = sp.eye(m) / m
    for j in range(d):
        put_edge(source, j, (j + 1) % d, (sp.I if j % m == m - 1 else 1) * t)
    for v in range(m):
        put_edge(target, v, (v + 1) % m, (sp.I if v == m - 1 else 1) * 2 * t)
    return source, target


def embedding(d):
    v = sp.zeros(d * d, d)
    for i in range(d):
        v[i * d + i, i] = 1
    return v


def direct_pt_negativity(bipartite, d):
    pt = sp.Matrix(d*d, d*d, lambda row, col:
                   bipartite[(row // d) * d + col % d, (col // d) * d + row % d])
    return (sum(abs(value) * multiplicity for value, multiplicity in pt.eigenvals().items()) - 1) / 2


def check_cycles():
    branch_count = 0
    for m in range(3, 10):
        d = 2 * m
        source, target = cyclic_pair(m)
        assert source.is_positive_definite and target.is_positive_definite
        reflect = sp.Matrix(m, m, lambda i, j: int(i == m - 1 - j))
        # These are sqrt(2) times the two local instrument operators.
        local = [sp.Matrix(m, d, lambda v, j: (-1)**(s*(j//m)) if v == j % m else 0)
                 for s in (0, 1)]
        assert sum((a.H*a for a in local), sp.zeros(d)) / 2 == sp.eye(d)
        for s, r in product(range(2), repeat=2):
            correction = reflect if (s+r) % 2 else sp.eye(m)
            a, b = correction * local[s], correction * local[r]
            restricted = a.multiply_elementwise(b) / 2
            conditional = restricted * source * restricted.H
            assert conditional.trace() == sp.Rational(1, 4)
            assert 4 * conditional == target
            if m == 3:
                v_in, v_out = embedding(d), embedding(m)
                physical_kraus = sp.kronecker_product(a, b) / 2
                physical_output = physical_kraus * v_in * source * v_in.H * physical_kraus.H
                assert 4 * physical_output == v_out * target * v_out.H
            branch_count += 1
        assert negativity(source) == negativity(target) == sp.Rational(1, 4)
        if m == 3:
            for coefficient in (source, target):
                v = embedding(coefficient.rows)
                assert direct_pt_negativity(v * coefficient * v.H, coefficient.rows) == sp.Rational(1, 4)
    return {'input_local_dimensions': list(range(6, 19, 2)), 'exact_outcome_states': branch_count,
            'six_level_full_bipartite_kraus_checks': 4, 'outcome_probability': '1/4',
            'source_and_target_negativity': '1/4', 'six_level_ranks': [6, 3]}


def test_star():
    source = sp.diag(32, 26, 20, 18) / 96
    for i, numerator in enumerate([2, 3, 4], 1):
        put_edge(source, 0, i, sp.Rational(numerator, 96))
    assert source.is_positive_definite
    cycle = sp.zeros(4)
    for i, j in enumerate([0, 2, 3, 1]):
        cycle[j, i] = 1
    phase = sp.diag(1, sp.I, -1, -sp.I)
    target = phase * (source / 3 + 2 * cycle * source * cycle.H / 3) * phase.H
    branches, weights = solve_equal_negativity_test(source, target)
    assert weights is not None and len(branches) == 6
    purity_drop = (source**2 - target**2).trace()
    assert purity_drop > 0
    # A second independent positive example forces the removable-target-phase case.
    path = sp.diag(32, 26, 20, 18) / 96
    for i in range(3):
        put_edge(path, i, i+1, sp.Rational(i+2, 96))
    assert path.is_positive_definite
    reversed_order = sp.eye(4)[:, ::-1]
    second_target = (path + reversed_order * path * reversed_order) / 2
    path_branches, path_weights = solve_equal_negativity_test(path, second_target)
    assert path_weights is not None
    return {'star_admissible_permutations': len(branches), 'star_purity_drop': str(purity_drop),
            'star_exact_mixture_reconstructed': True,
            'path_diameter': 3, 'path_admissible_permutations': len(path_branches)}


def conjugate_pair():
    q = sp.diag(sp.Rational(1, 2), sp.Rational(1, 3), sp.Rational(1, 6))
    for i, j, sign in [(0, 1, 1), (1, 2, 1), (2, 0, sp.I)]:
        put_edge(q, i, j, sp.Rational(1, 24) * sign)
    return q, q.conjugate()


def moment(matrix, k):
    d = sp.diag(*matrix.diagonal())**k
    return sp.expand((d * matrix * d**2 * matrix * d**3 * matrix).trace())


def check_conjugates():
    q, other = conjugate_pair()
    assert q.is_positive_definite
    branches, values = solve_equal_negativity_test(q, other)
    assert values is None and len(branches) == 3
    p = sp.Matrix(q.diagonal()).T
    # A second infeasibility certificate on the populations alone.
    best = max(sum(p[i] * p[j] for i, j in enumerate(perm)) for perm, _ in branches)
    population_gap = p.dot(p) - best
    assert population_gap == sp.Rational(1, 36)
    triangle = q[0, 1] * q[1, 2] * q[2, 0]
    for k in range(1, 13):
        vandermonde = sp.Matrix([[x**(k*j) for j in (1, 2, 3)] for x in p]).det()
        assert sp.im(moment(q, k)) == sp.im(triangle) * vandermonde != 0
    two_level = sp.Matrix([[sp.Rational(3, 5), sp.I/13], [-sp.I/13, sp.Rational(2, 5)]])
    equal_diagonal = sp.eye(3)/3
    put_edge(equal_diagonal, 0, 1, sp.Rational(1, 15))
    put_edge(equal_diagonal, 1, 2, sp.I/17)
    for c in [two_level, equal_diagonal, q.conjugate()]:
        assert c.is_positive_definite
        for k in range(1, 4):
            fc = moment(c, k)
            assert fc != 0
            a = moment(sp.kronecker_product(q, c), k)
            b = moment(sp.kronecker_product(other, c), k)
            assert sp.expand(a - moment(q, k)*fc) == 0
            assert sp.expand(b - moment(other, k)*fc) == 0 and a != b
    copies = sp.kronecker_product(q, q)
    assert sp.expand(moment(copies, 2) - moment(q, 2)**2) == 0
    return {'qutrit_permutations_passing_phase_test': len(branches),
            'population_separation_gap': str(population_gap),
            'imaginary_F1': str(sp.im(moment(q, 1))), 'exact_determinant_checks': 12,
            'catalyst_comparisons': 9, 'two_copy_multiplicativity': True}


if __name__ == '__main__':
    print(json.dumps({'cycles': check_cycles(), 'finite_tests': test_star(),
                      'tensor_obstruction': check_conjugates()}, indent=2))
