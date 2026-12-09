"""Build or independently compare the three rational five-dimensional witnesses."""
import argparse
from fractions import Fraction as F
from itertools import combinations
import json
from math import lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCALES = {"submission": F(1), "intermediate": F(3, 2), "crossover": F(15, 8)}
BASIS = ((1, 0, 0, -1), (0, 1, 0, -1), (0, 0, 1, -1), (0, 0, 0, 2))
HALF = F(1, 2)
REPS = ((0, 0, 0, 0), (1, 0, 0, 0), (HALF,) * 4, (HALF, -HALF, HALF, HALF))


def determinant(matrix):
    if not matrix:
        return 1
    return sum((-1)**j * v * determinant([row[:j] + row[j+1:] for row in matrix[1:]])
               for j, v in enumerate(matrix[0]))


def denominator_and_integers(rows):
    den = lcm(*(F(v).denominator for row in rows for v in row))
    return den, [[int(v * den) for v in row] for row in rows]


def make_witness(u):
    squared_step = max(2 - u, F(1, 8))
    gram = [[u * sum(x*y for x, y in zip(b, c)) for c in BASIS] + [0] for b in BASIS]
    gram.append([0, 0, 0, 0, 16 * squared_step])
    offsets = []
    for j, rep in enumerate(REPS):
        coeff = list(rep[:3]) + [F(sum(rep), 2)]
        assert tuple(sum(q * b[i] for q, b in zip(coeff, BASIS)) for i in range(4)) == rep
        offsets.append([F(q) % 1 for q in coeff] + [F(j, 4)])
    gram_den, matrix = denominator_and_integers(gram)
    offset_den, motif = denominator_and_integers(offsets)
    assert len(set(map(tuple, motif))) == 4
    ratio_squared = F(64, determinant(gram))
    assert ratio_squared == 1 / (u**4 * squared_step)
    return {"gram_den": gram_den, "gram": matrix, "offset_den": offset_den, "offsets": motif}, ratio_squared


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate packing files")
    args = parser.parse_args()
    assert abs(determinant([list(b) for b in BASIS])) == 2
    for r, s in combinations(REPS, 2):
        diff = [F(x) - y for x, y in zip(r, s)]
        assert sum(v*v for v in diff) == 1
        assert any(v.denominator != 1 for v in diff) or sum(diff) % 2 == 1
    end = F(15, 8)
    assert 1 < F(8, 5) < end and end**4 * (2-end) == F(50625, 32768) > 1
    for label, scale in SCALES.items():
        witness, ratio = make_witness(scale)
        path = HERE / label / "packing.json"
        if args.write:
            path.parent.mkdir(exist_ok=True)
            path.write_text(json.dumps(witness, indent=2) + "\n")
        assert json.loads(path.read_text()) == witness
        print(f"{label}: a^2={scale}, squared density ratio={ratio}")
    print("Six tetrahedron edges, four cosets, cell determinant and both profile endpoints verified.")


if __name__ == "__main__":
    main()
