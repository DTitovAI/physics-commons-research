"""Independent marginal-space calculation by finite assignments and dynamic programming."""
from itertools import combinations, combinations_with_replacement, permutations, product
from fractions import Fraction
import json


def assignment(start, end, matrix):
    return min(sum(matrix[a][b] for a, b in zip(start, order))
               for order in set(permutations(end)))


def compose(left, right):
    return [[min(x + y for x, y in zip(row, col)) for col in zip(*right)]
            for row in left]


def check_laws(d):
    laws = list(combinations_with_replacement(range(len(d)), 3))
    one = [[assignment(x, y, [[v * v for v in row] for row in d]) for y in laws] for x in laws]
    current = one
    checks = 0
    for m in range(1, 6):
        def cost(v):
            a, b = divmod(v, m)
            return m * a * a + b * (2 * a + 1)
        matrix = [[cost(v) for v in row] for row in d]
        exact = [[assignment(x, y, matrix) for y in laws] for x in laws]
        assert current == exact
        checks += len(laws) ** 2
        current = compose(current, one)
    return checks


def monotone_cost(p, q, power):
    # A list of 100 sorted atom locations is the quantile coupling on the line.
    x = [i for i, mass in enumerate(p) for _ in range(mass)]
    y = [i for i, mass in enumerate(q) for _ in range(mass)]
    return Fraction(sum(abs(i - j) ** power for i, j in zip(x, y)), len(x))


def weighted_graphs():
    # All edge-length patterns on K4. A zero length below means an absent edge.
    edges = list(combinations(range(4), 2))
    inf = 10**6
    def distances(lengths, power):
        m = [[0 if i == j else inf for j in range(4)] for i in range(4)]
        for (i,j),length in zip(edges,lengths):
            if length:
                m[i][j] = m[j][i] = length**power
        for k in range(4):
            for i in range(4):
                for j in range(4):
                    m[i][j] = min(m[i][j], m[i][k]+m[k][j])
        return m
    total = 0
    factors = set()
    for lengths in product(range(4), repeat=6):
        d = distances(lengths, 1)
        if max(d[0]) == inf:
            continue
        delta = distances(lengths, 2)
        square = [[x*x for x in row] for row in d]
        assert compose(compose(square, square), square) == delta
        factor = max(Fraction(square[i][j], delta[i][j]) for i,j in edges)
        assert 1 <= factor <= 3
        factors.add(factor)
        total += 1
    assert min(factors) == 1 and max(factors) == 3 and Fraction(9,5) in factors
    return {"connected_length_patterns":total, "distinct_exact_factors":len(factors),
            "factor_min":str(min(factors)), "factor_max":str(max(factors))}


if __name__ == "__main__":
    graphs = {"line4": [[abs(i - j) for j in range(4)] for i in range(4)],
              "cycle4": [[min(abs(i - j), 4 - abs(i - j)) for j in range(4)] for i in range(4)],
              "star4": [[0 if i == j else 1 if 0 in (i, j) else 2 for j in range(4)] for i in range(4)],
              "clique3": [[int(i != j) for j in range(3)] for i in range(3)]}
    positive = ([98, 1, 1], [1, 1, 98])
    w1, c = (monotone_cost(*positive, k) for k in (1, 2))
    assert (w1, c) == (Fraction(194, 100), Fraction(386, 100))
    # Exact reversible local dynamics for that path. x/y = 2 on both edges.
    p, q = ([Fraction(v, 100) for v in law] for law in positive)
    j = Fraction(97, 100)
    flux = (2 * j, j)
    for t in [Fraction(i, 8) for i in range(9)]:
        r = [(1 - t) * a + t * b for a, b in zip(p, q)]
        invariant = [v * (2 ** i) for i, v in enumerate(r)]
        for i in range(2):
            assert invariant[i] * flux[0] / r[i] == invariant[i+1] * flux[1] / r[i+1]
        assert [q[i] - p[i] for i in range(3)] == [-j, 0, j]
    print(json.dumps({"marginal_pair_slice_tests": {k: check_laws(v) for k, v in graphs.items()},
                      "weighted_four_vertex_graphs": weighted_graphs(),
                      "strictly_positive_example": {"static_cost": str(c), "two_slices": str(w1),
                      "reversible_edge_time_checks": 18}}, indent=2))
