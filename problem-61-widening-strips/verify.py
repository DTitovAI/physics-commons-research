"""Enumerate all interior and exterior spin configurations, retaining ties exactly."""
from itertools import product
from random import Random
import json


def products(n):
    return list(product((-1, 1), repeat=n))


def test(widths, rng):
    vertices = [(i, j) for i, h in enumerate(widths) for j in range(h)]
    edges = []
    for u, (i, j) in enumerate(vertices):
        for v in [(i+1, j), (i, j+1)]:
            if v in vertices:
                edges.append((u, vertices.index(v)))
    attachments = [u for u, (i, _) in enumerate(vertices) if i in (0, len(widths)-1)]
    spins = products(len(vertices))
    weights = [rng.choice([-17, -10, -5, -1, 1, 5, 10, 17]) for _ in edges]
    terminal = [rng.choice([-4, -2, -1, 1, 2, 4]) for _ in attachments]
    signs = [tuple(s[u]*s[v] for u, v in edges) for s in spins]
    internal = [-sum(x*y for x, y in zip(values, weights)) for values in signs]
    budget = sum(map(abs, terminal))
    partition = max(min(a, budget-a) for a in
                    (sum(abs(v) for v, t in zip(terminal, side) if t == 1)
                     for side in products(len(terminal))))
    frozen = {}
    ordinary = 0
    for e, weight in enumerate(weights):
        plus = min(internal[i]+weight for i in range(len(spins)) if signs[i][e] == 1)
        minus = min(internal[i]-weight for i in range(len(spins)) if signs[i][e] == -1)
        margin = 2*weight - (plus-minus)
        ordinary += int(abs(margin) > budget)
        if abs(margin) > 2*partition:
            frozen[e] = 1 if margin > 0 else -1
    tested = 0
    for boundary in products(len(terminal)):
        field = [j * b for j, b in zip(terminal, boundary)]
        full = [energy-sum(f*s[u] for f, u in zip(field, attachments))
                for energy, s in zip(internal, spins)]
        best = min(full)
        for i, energy in enumerate(full):
            if energy == best:
                assert all(signs[i][e] == expected for e, expected in frozen.items())
                tested += len(frozen)
    return ordinary, len(frozen), tested, 2**len(terminal)


def sharpness():
    # Doubled units permit an exact strict reversal without fractions.
    outcomes = {}
    for coupling in (1, 2, 3):
        pairs = products(2)
        energy = [-coupling*a*b-2*a+2*b for a, b in pairs]
        outcomes[coupling] = sorted({a*b for (a, b), e in zip(pairs, energy) if e == min(energy)})
    assert outcomes == {1: [-1], 2: [-1, 1], 3: [1]}
    return outcomes


if __name__ == "__main__":
    rng = Random(6103070)
    totals = [0]*4
    shapes = [(2, 2, 2), (1, 2, 3), (2, 3, 2), (3, 2, 3)]
    for shape in shapes:
        for _ in range(25):
            for i, x in enumerate(test(shape, rng)):
                totals[i] += x
    assert 0 < totals[0] < totals[1] and totals[2] > totals[1]
    print(json.dumps({"blocks": 100, "basic_certificates": totals[0],
                      "partition_certificates": totals[1],
                      "minimizer_bond_comparisons": totals[2],
                      "exterior_configurations": totals[3],
                      "threshold_example_allowed_products": sharpness()}, indent=2))
