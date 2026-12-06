"""Independent finite-box controls for the signed-count proof. No optimizer or proof reports."""

from collections import Counter
from itertools import product, combinations
from fractions import Fraction as F
import numpy as np


def single_triangle():
    # On two complete spin-half pairs A and B use four times each dot product.
    # Four times S_i.S_j = 2 Swap(i,j) - I. Singlet and triplet projectors
    # are stored at twice their physical scale.
    I = np.eye(16, dtype=np.int64)

    def swap(i, j):
        u = np.arange(16)
        t = ((u >> i) ^ (u >> j)) & 1
        return I[:, u ^ (t << i) ^ (t << j)]

    def dot(i, j):
        return 2 * swap(i, j) - I

    qa = I + swap(0, 1)
    qb = I + swap(2, 3)
    assert np.array_equal(qa @ qa, 2 * qa) and np.array_equal(qb @ qb, 2 * qb)
    tip = dot(0, 2) + dot(1, 2)
    other = dot(0, 3) + dot(1, 3)
    twice_diagonal = tip + other
    twice_off = tip - other
    assert np.array_equal(qa @ tip, 2 * tip)
    assert np.array_equal(qb @ twice_diagonal, twice_diagonal @ qb)
    assert not np.any(qb @ twice_off @ qb)
    sb = 2 * I - qb
    assert not np.any(sb @ twice_off @ sb)
    raised = qb @ twice_off @ sb
    assert np.array_equal(raised + raised.T, 4 * twice_off)
    for i, j in product((-1, 1), repeat=2):
        charge = i * qa + j * qb
        up = raised if j > 0 else raised.T
        assert np.array_equal(charge @ up - up @ charge, 2 * up)
    print("Integer two-dimer decomposition and all four sign choices verified")


def torus(shape):
    nx, ny, nz = shape

    def shift(p, a, b, c):
        x, y, z = p
        return ((x + a) % nx, (y + b) % ny, (z + c) % nz)

    def bond(a, b):
        assert a != b
        return tuple(sorted([a, b]))

    sites = list(product(range(nx), range(ny), range(nz)))
    dimers = {}
    owner = {}
    tips = {}
    for p in sites:
        x, y, z = p
        if (x + y) % 2:
            continue
        up = (x + z) % 2 == 0
        d0 = [p, shift(p, 1, 1, 0)]
        d1 = [shift(p, 0, 1, 0), shift(p, 1, 0, 0)]
        dimers[p], tips[p] = (d0, d1) if up else (d1, d0)
        for s in dimers[p]:
            assert s not in owner
            owner[s] = p
    assert len(owner) == len(sites)
    physical = Counter(
        bond(p, shift(p, a, b, 0)) for p in sites for a, b in [(1, 0), (0, 1)]
    )
    reference = Counter(bond(p, shift(p, 1, b, 0)) for p in dimers for b in (-1, 1))
    vertical = Counter(bond(p, shift(p, 0, 0, 1)) for p in dimers)
    assert (
        set(physical.values())
        == set(reference.values())
        == set(vertical.values())
        == {1}
    )
    triangles = Counter()
    links = Counter()
    for p, ends in dimers.items():
        for tip in tips[p]:
            links[bond(p, owner[tip])] += 1
            for s in ends:
                triangles[bond(s, tip)] += 1
    assert triangles == physical and links == reference
    for rho in [F(231, 250), F(119, 125), F(1)]:
        split = Counter()
        expected = Counter({e: rho * w for e, w in physical.items()})
        for p, ends in dimers.items():
            for tip in tips[p]:
                for s, t in product(ends, dimers[owner[tip]]):
                    split[bond(s, t)] += (1 + rho if t == tip else 1 - rho) / 2
        for left, right in reference:
            for s, t in product(dimers[left], dimers[right]):
                expected[bond(s, t)] += (1 - rho) / 2
        assert split == expected
    print(
        "Torus",
        *shape,
        "planar edges",
        len(physical),
        "triangles",
        len(links),
        "vertical pairs",
        len(vertical),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    single_triangle()
    for d in [(4, 4, 4), (4, 6, 4), (6, 4, 6), (6, 6, 6), (8, 10, 4), (12, 8, 6)]:
        torus(d)
