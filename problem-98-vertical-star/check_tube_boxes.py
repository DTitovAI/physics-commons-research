"""Direct, uncompressed real-space checks on two different periodic tori."""

import argparse, json
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from tube_geometry import add, build, dot, group, occupied_square, onsite, transform
from tube_exact import cell_polynomial


def check(data, L):
    if not __debug__:
        raise RuntimeError("Run the verifier with Python assertions enabled")
    cell = cell_polynomial(data)
    pairs, _, _ = build()
    local_triplets = {}
    for pair in pairs + [occupied_square(0, 0, z)[0] for z in (-1, 1)]:
        for w, v in onsite(pair).items():
            add(local_triplets, w, v / 10)
    summed = {}
    triplets = {}
    reference = {}
    reftriplets = {}

    def wrap(p):
        x, y, z = p
        return (x % 4, y % 4, z % L)

    def terms(poly, weight, out):
        for w, c in poly.items():
            add(out, w, c * weight)

    for s in group():
        for t in product((0, 2), (0, 2), range(0, L, 2)):
            for poly, out in ((cell, summed), (local_triplets, triplets)):
                for w, v in poly.items():
                    image = tuple(
                        sorted(
                            (
                                *wrap(
                                    tuple(a + b for a, b in zip(transform(p[:3], s), t))
                                ),
                                p[3],
                            )
                            for p in w
                        )
                    )
                    add(out, image, v * F(4, len(group())))
    g = F(data["planar_coupling"])
    h = F(data["vertical_coupling"])
    for x, y, z in product(range(4), range(4), range(L)):
        for dx, dy in ((0, 1), (1, 0)):
            terms(dot(((x, y, z),), (wrap((x + dx, y + dy, z)),)), g, reference)
        if x % 2 == y % 2:
            pair = occupied_square(x, y, z)[0]
            top = occupied_square(x, y, (z + 1) % L)[0]
            terms(onsite(pair), 1, reftriplets)
            terms(onsite(pair), 1, reference)
            terms(dot(pair, top), h, reference)
    assert summed == reference and triplets == reftriplets
    return dict(
        sides=[4, 4, L],
        matched_pauli_coefficients=len(reference),
        matched_triplet_coefficients=len(triplets),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("input", type=Path)
    z = ap.parse_args()
    data = json.loads(z.input.read_text())
    print(json.dumps([check(data, L) for L in (4, 6)]))
