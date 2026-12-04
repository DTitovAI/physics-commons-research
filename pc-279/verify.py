"""Check the sign chambers, the family of local weights, and the attaining witness."""
from fractions import Fraction
from functools import reduce
from itertools import combinations, product
from math import gcd, sqrt
from pathlib import Path
import json

SIGNS = [(1,) + s for s in product((1, -1), repeat=3)]
TETRA = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
COLUMNS = list(zip(*TETRA))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def det3(rows):
    a, b, c = rows
    return sum(a[i] * (b[(i+1) % 3] * c[(i+2) % 3] -
                       b[(i+2) % 3] * c[(i+1) % 3]) for i in range(3))


def rays():
    result = set()
    for triple in combinations(SIGNS, 3):
        normal = tuple((-1)**j * det3([r[:j] + r[j+1:] for r in triple])
                       for j in range(4))
        divisor = reduce(gcd, normal)
        if divisor:
            orientation = next(x for x in normal if x)
            result.add(tuple(x // divisor * (1 if orientation > 0 else -1) for x in normal))
    return result


def check_weights(lengths):
    a, b, c = lengths
    t = b + c - sqrt(b*b + c*c)
    weights = dict.fromkeys(SIGNS, 0.0)
    for sign in SIGNS:
        if abs(sum(sign)) == 2:
            weights[sign] = t/2
    for column, side in zip(COLUMNS, lengths):
        weights[column] = side-t
    gauge = a + sqrt(b*b+c*c)
    assert min(weights.values()) >= -1e-11
    assert abs(sum(weights.values()) - gauge) < 1e-11
    for ray in RAYS:
        target = sqrt(sum((side*dot(ray, col))**2 for side, col in zip(lengths, COLUMNS)))
        support = sum(weight*abs(dot(ray, sign)) for sign, weight in weights.items())
        assert support+1e-10 >= target


def verify_witness():
    w = json.loads((Path(__file__).parent/'submission'/'witness.json').read_text())
    def decode(row):
        x, y, z, d = row
        assert d > 0 and x*x+y*y+z*z == d*d
        return [Fraction(v, d) for v in (x, y, z)]
    alice = [decode(v) for v in w['alice']]
    bob = [decode(v) for v in w['bob']]
    cols = list(zip(*w['matrix']))
    classical = max(sum(abs(dot(s, col)) for col in cols) for s in SIGNS)
    assert sum(abs(dot(w['signs'], col)) for col in cols) == classical == 4
    value = sum(m*dot(a, b) for row, a in zip(w['matrix'], alice) for m, b in zip(row, bob))
    assert value/classical == Fraction(1393, 985)
    return str(value/classical)


RAYS = rays()
if __name__ == '__main__':
    expected = set(SIGNS)
    for i, j in combinations(range(4), 2):
        for s in (1, -1):
            expected.add(tuple(1 if k == i else s if k == j else 0 for k in range(4)))
    assert RAYS == expected
    sides = [(a, b, c) for a in range(11) for b in range(a+1) for c in range(b+1)]
    for widths in sides:
        check_weights(widths)
    print(f'{len(RAYS)} projective rays; {len(sides)} test triples; witness R = {verify_witness()}')
