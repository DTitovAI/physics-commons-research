"""Spin-half coordinates and space-group actions on the stacked dimer covering."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

G = F(63, 100)
H = F(9, 100)


def site(x, y, z):
    return (x % 4, y % 4, z)


def occupied_square(x, y, z):
    corners = [site(x + a, y + b, z) for a, b in product(range(2), repeat=2)]
    ii = (0, 3) if (x + z) % 2 == 0 else (1, 2)
    return tuple(sorted(corners[i] for i in ii)), tuple(
        sorted(corners[i] for i in range(4) if i not in ii)
    )


def build():
    pairs, triangles = [], []
    for x, y in product(range(4), repeat=2):
        if x % 2 != y % 2:
            continue
        pair, apices = occupied_square(x, y, 0)
        pairs.append(pair)
        triangles.extend((pair, (a,)) for a in apices)
    assert len(set(s for pair in pairs for s in pair)) == 16
    horizontal = Counter(
        tuple(sorted((a, b))) for pair, (b,) in triangles for a in pair
    )
    assert horizontal == Counter(
        tuple(sorted((site(x, y, 0), site(x + dx, y + dy, 0))))
        for x, y in product(range(4), repeat=2)
        for dx, dy in ((1, 0), (0, 1))
    )
    upper = occupied_square(0, 0, 1)[0]
    return pairs, triangles, upper


def transform(p, s):
    swap, sx, sy, sz, dx, dy, dz = s
    x, y, z = p
    if swap:
        x, y = y, x
    return sx * x + dx, sy * y + dy, sz * z + dz


@lru_cache(None)
def group():
    def dimer(x, y, z):
        if (x + z) % 2 == 0:
            return {(x, y, z), (x + 1, y + 1, z)}
        return {(x + 1, y, z), (x, y + 1, z)}

    out = []
    for s in product((0, 1), (-1, 1), (-1, 1), (-1, 1), (0, 1), (0, 1), (0, 1)):
        for x, z in product(range(2), repeat=2):
            img = {transform(p, s) for p in dimer(x, x, z)}
            a, b, c = map(min, zip(*img))
            if (a - b) % 2 or dimer(a, b, c) != img:
                break
        else:
            out.append(s)
    assert len(out) == 32
    return out


def add(poly, word, v):
    if v:
        poly[word] = poly.get(word, 0) + v
        if not poly[word]:
            del poly[word]


def dot(left, right):
    d = {}
    for p, q in product(left, right):
        assert p != q
        for a in "XYZ":
            add(d, tuple(sorted(((*p, a), (*q, a)))), F(1, 4))
    return d


def onsite(dimer):
    w = dot(dimer[:1], dimer[1:])
    w[()] = F(3, 4)
    return w
