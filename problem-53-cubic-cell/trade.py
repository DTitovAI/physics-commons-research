"""Construct the eight-for-eight exchange and check all distances on the torus."""

import json
import sys
from itertools import combinations, product
from pathlib import Path


def witness():
    original = {
        tuple(2 * x for x in bits)
        for bits in product((0, 1), repeat=5)
        if sum(bits) % 2 == 0
    }
    # These are physical coordinates in units of 1/2, modulo 4.
    shifted = {
        tuple((x + int(i > 0 and point[0] == 2)) % 4 for i, x in enumerate(point))
        for point in original
    }
    assert (
        len(original & shifted)
        == len(original - shifted)
        == len(shifted - original)
        == 8
    )
    distances = [
        sum(min(abs(x - y), 4 - abs(x - y)) ** 2 for x, y in zip(p, q))
        for p, q in combinations(shifted, 2)
    ]
    assert len(distances) == 120 and min(distances) == 8
    assert all((len({v % 2 for v in p[:4]}) == 2) for p in shifted - original)
    # Coordinates divided by 4 are fractions of the length-two period.
    gram = [[4 * int(i == j) for j in range(5)] for i in range(5)]
    return {
        "gram_den": 1,
        "gram": gram,
        "offset_den": 4,
        "offsets": [list(p) for p in sorted(shifted)],
    }


if __name__ == "__main__":
    target = Path(__file__).parent / "submission" / "packing.json"
    data = witness()
    if sys.argv[1:] == ["--write"]:
        target.parent.mkdir(exist_ok=True)
        target.write_text(json.dumps(data, indent=2) + "\n")
    assert json.loads(target.read_text()) == data
    print(
        "Eight retained, eight removed, eight inserted. All 120 torus distances checked."
    )
    print("The minimum squared separation is exactly 2, the density ratio exactly 1.")
