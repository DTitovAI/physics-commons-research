"""Check a rational (2,2,2) extension using only the Python standard library."""

import json, sys
from pathlib import Path
from fractions import Fraction as Q
from itertools import product, permutations
from math import lcm
from collections import Counter

path = (
    Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("ideal.json")
)
d = json.loads(path.read_text())
if Q(d["independent"]) != 0:
    raise ValueError("this comparison is for ideal EJM")
atoms = [(tuple(map(int, x)), Q(p)) for x, p in d["weights"]]
if (
    any(len(x) != 12 or max(x) > 3 or v <= 0 for x, v in atoms)
    or sum(v for x, v in atoms) != 1
):
    raise ValueError("bad atoms")
den = lcm(*(v.denominator for _, v in atoms))
pair = Counter()
star = Counter()
colors = list(permutations(range(4)))
# The distribution is explicitly constructed as a mixture of uniform group averages.
for x, v in atoms:
    n = int(den * v)
    edge = {}
    for a, i, j in product(range(3), range(2), range(2)):
        edge[frozenset([((a + 1) % 3, i), ((a + 2) % 3, j)])] = x[4 * a + 2 * i + j]
    for perm in permutations(range(3)):
        for flips in product(range(2), repeat=3):

            def y(a, i, j):
                b, c = (a + 1) % 3, (a + 2) % 3
                return edge[
                    frozenset([(perm[b], i ^ flips[b]), (perm[c], j ^ flips[c])])
                ]

            p = tuple(y(a, i, i) for i in (0, 1) for a in (0, 1, 2))
            h = (y(0, 0, 0), y(0, 1, 1), y(1, 1, 0), y(1, 1, 1), y(2, 0, 1), y(2, 1, 1))
            for col in colors:
                pair[tuple(col[a] for a in p)] += n
                star[tuple(col[a] for a in h)] += n


def target(t):
    return [25, 1, 5][len(set(t)) - 1]


if sum(pair.values()) != den * 1152 or sum(star.values()) != den * 1152:
    raise ArithmeticError("normalization")
for w in product(range(4), repeat=6):
    if 256**2 * pair[w] != den * 1152 * target(w[:3]) * target(w[3:]):
        raise ArithmeticError("pair mismatch")
    if star[w] != star[(0,) + w[1:]]:
        raise ArithmeticError("star mismatch")
print(
    json.dumps(
        dict(
            positive=True,
            atoms=len(atoms),
            transformations=1152,
            denominator=den,
            paired_words=4096,
            independence_words=4096,
        )
    )
)
