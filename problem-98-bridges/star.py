"""Integer spin-star polynomial and all physical Pauli weights of the new interpolation anchor."""

import sys
from pathlib import Path
from itertools import product
from fractions import Fraction as F
import numpy as np

sys.path.insert(
    0, str(Path(__file__).resolve().parent.parent / "problem-98-correlations")
)
from verify import add, dot, group, norm_word, translated, endpoints
from mixed_cells import apices
from certificate import onsite

Q = F(9, 200)


def cell():
    centre = endpoints((0, 0, 0))
    tips = tuple(apices((0, 0, 0)))
    bath = tips + endpoints((0, 0, -1)) + endpoints((0, 0, 1))
    assert len(set(centre + bath)) == 8
    words = dot(centre, bath)
    for w, c in onsite(centre).items():
        add(words, w, 4 * c)
    return words


def orbit():
    target = {}

    def put(poly, a):
        for w, c in poly.items():
            add(target, norm_word(w), a * c)

    for x, y, z in product(range(2), repeat=3):
        for r in ((x + 1, y, z), (x, y + 1, z)):
            put(dot(((x, y, z),), (r,)), 1)
        if x == y:
            d = endpoints((0, x, z))
            put(onsite(d), 4)
            put(dot(d, endpoints((0, x, z + 1))), 2)
    w = cell()
    acc = {}
    for t in group():
        for k, c in translated(w, t):
            add(acc, norm_word(k), F(4, len(group())) * c)
    assert acc == target
    return len(acc)


def polynomial():
    # 4 S_i.S_j = 2 swap(i,j) - I. Test the annihilating polynomial of four times the star.
    I = np.eye(256, dtype=np.int64)

    def four(i, j):
        return 2 * I.reshape([2] * 8 + [256]).swapaxes(i, j).reshape(256, 256) - I

    H = 4 * (four(0, 1) + 3 * I) + sum(four(i, j) for i in [0, 1] for j in range(2, 8))
    assert np.array_equal(H, H.T)
    R = I
    for k in range(8):
        factor = H - 4 * k * I
        assert int(abs(R).max()) * int(abs(factor).sum(0).max()) < 2**62
        R = R @ factor
    assert not R.any()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    polynomial()
    print(
        "Verified the 256-dimensional star and", orbit(), "periodic Pauli coefficients."
    )
