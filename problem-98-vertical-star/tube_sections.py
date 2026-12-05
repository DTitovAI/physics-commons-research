"""Compare physical couplings after all dimers outside a fixed column are put in singlets."""

from collections import Counter
from fractions import Fraction as F
from itertools import product


def lattice(nx, ny, height):
    def wrap(x, y, z):
        return x % nx, y % ny, z % height

    def pair(x, y, z):
        corners = ((0, 0), (1, 1)) if (x + z) % 2 == 0 else ((1, 0), (0, 1))
        return tuple(sorted(wrap(x + i, y + j, z) for i, j in corners))

    pairs = []
    bonds = []
    for x, y, z in product(range(nx), range(ny), range(height)):
        v = (x, y, z)
        for i, j in ((0, 1), (1, 0)):
            bonds.append((v, wrap(x + i, y + j, z), F(63, 100)))
        if x % 2 == y % 2:
            d = pair(x, y, z)
            pairs.append(d)
            bonds.append((*d, F(1)))
            for a, b in product(d, pair(x, y, z + 1)):
                bonds.append((a, b, F(9, 100)))
    return pairs, bonds


def compressed(pairs, bonds, mapping):
    # mapping names the retained physical sites in a common coordinate system.
    retained = {x for d in pairs if all(x in mapping for x in d) for x in d}
    assert retained == set(mapping)
    coefficients = Counter()
    for a, b, w in bonds:
        if a in mapping and b in mapping:
            coefficients[tuple(sorted((mapping[a], mapping[b])))] += w
    return len(retained) // 2, coefficients


def check():
    if not __debug__:
        raise RuntimeError("Run the verifier with Python assertions enabled")
    bulk, tube = lattice(8, 8, 6), lattice(4, 4, 6)
    reports = []
    for dx, dy in product(range(2), repeat=2):
        x0, y0 = 2 + dx, 2 + dy
        sites = {
            p
            for d in bulk[0]
            if all(x0 <= x < x0 + 3 and y0 <= y < y0 + 3 for x, y, z in d)
            for p in d
        }
        original = {p: p for p in sites}
        image = {(x % 4, y % 4, z): (x, y, z) for x, y, z in sites}
        assert len(original) == len(image)
        a = compressed(*bulk, original)
        b = compressed(*tube, image)
        assert a == b
        reports.append((a[0], len(a[1])))
    print(
        "Retained dimers and matched physical exchange coefficients at all four planar origins:",
        reports,
    )


if __name__ == "__main__":
    check()
