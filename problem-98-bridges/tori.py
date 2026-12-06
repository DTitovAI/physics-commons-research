"""Direct incidence checks on small periodic lattices for the face switch and spin star."""

from itertools import product
from collections import Counter
from math import prod


def check(size):
    def wrap(p):
        return tuple(a % b for a, b in zip(p, size, strict=True))

    def move(p, v):
        return wrap(tuple(a + b for a, b in zip(p, v, strict=True)))

    rx, ry, rz = range(size[0]), range(size[1]), range(size[2])
    points = set(product(rx, ry, rz))
    a = {p for p in points if (p[0] - p[1]) % 2 == 0}
    owner = {}
    tips = {}
    for p in a:
        x, y, z = p
        tile = {wrap((x + i, y + j, z)) for i, j in product((0, 1), repeat=2)}
        shift = (x + z) % 2
        ends = {wrap((x + shift, y, z)), wrap((x + 1 - shift, y + 1, z))}
        assert len(ends) == 2 and not owner.keys() & ends
        for s in ends:
            owner[s] = p
        tips[p] = tile - ends
    assert set(owner) == points and 2 * len(a) == prod(size)
    incoming = Counter()
    plane = Counter()
    vertical = Counter()
    u, v, k = (1, -1, 0), (1, 1, 0), (0, 0, 1)
    for p in a:
        assert len(tips[p]) == 2
        nexts = {owner[s] for s in tips[p]}
        assert len(nexts) == 2 and p not in nexts
        incoming.update(nexts)
        for e, f in ((u, v), (u, k), (v, k)):
            face = {p, move(p, e), move(p, f), move(move(p, e), f)}
            assert len(face) == 4 and face <= a
            (plane if f == v else vertical).update(face)
    assert all((incoming[p], plane[p], vertical[p]) == (2, 4, 8) for p in a)
    return len(a)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    boxes = list(product((4, 6, 8, 10), repeat=3))
    print("Boxes", len(boxes), "dimer positions", sum(map(check, boxes)))
