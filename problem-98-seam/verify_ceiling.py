"""Test rational trial vectors against the entire specified face-transfer family."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from flint import fmpq, fmpq_mat
import numpy as np
from cells import HERE, NAMES, T, sectors


def exact_sum_products(a, b):
    return sum(int(x) * int(y) for x, y in zip(a, b, strict=True))


def make_chunks(mat):
    """Signed radix expansion to keep each integer sparse matrix-vector product exact."""
    step = 2**17
    digits = mat.copy()
    digit_place = 1
    chunks = []
    entries = digits.data.copy()
    while np.any(entries):
        sign = np.sign(entries)
        digits.data = sign * (np.abs(entries) % step)
        current = digits.copy()
        current.eliminate_zeros()
        bound = int(np.asarray(abs(current).sum(axis=1)).max())
        chunks.append((digit_place, current, bound))
        entries = sign * (np.abs(entries) // step)
        digit_place *= step
    return chunks


def quadratic(v, chunks):
    maximum = max(1, int(np.abs(v).max()))
    result = 0
    for place, mat, bound in chunks:
        assert maximum * bound < 2**62
        result += place * exact_sum_products(v, mat @ v)
    return result


def expectations(vector, wt, occ, features, baseline, exchanges):
    k = occ.shape[1]
    v = vector.astype(np.int64)
    assert max(abs(int(i)) for i in v) < 2**30
    max_norm = sum(int(i)**2 for i in v) * int(wt.max())
    assert max_norm * k * max(2, int(abs(features).max())) < 2**62
    weighted = v * v * wt
    norm = F(int(weighted @ occ.sum(axis=1)), k)
    assert norm > 0
    row = [F(0)] * len(NAMES)
    for i, n in enumerate(weighted @ features[:, :24]):
        row[i] = F(int(n), 2) / norm
    for key, (chunks, den) in exchanges.items():
        row[NAMES.index(key)] = F(quadratic(v, chunks), den) / norm
    base = F(0) if baseline is None else F(quadratic(v, baseline[0]), baseline[1]) / norm
    # Setting the sum of the nine onsite charges to zero removes one variable.
    return base, [a - row[8] for a in row[:8]] + row[9:]


def gather(vector_map, convert=False):
    data = {}
    for kind in ("seam", "bulk"):
        def consume(mask, sign, raw, den, wt, occ, fi, matrices):
            sector = f"{kind}{mask}" + ("p" if sign == 1 else "m")
            names = [k for k in vector_map if k.split("_")[0] == sector]
            if not names:
                return
            base = None if raw is None else (make_chunks(raw), den)
            terms = {k: (make_chunks(m), d) for k, (m, d) in matrices.items()}
            for name in names:
                v = vector_map[name]
                if convert:
                    metric = wt * occ.sum(axis=1) / occ.shape[1]
                    v = np.rint(2**24 * v / np.sqrt(metric)).astype(np.int32)
                    vector_map[name] = v
                assert v.dtype == np.int32 and v.shape == (len(wt),)
                data[name] = expectations(v, wt, occ, fi, base, terms)
        sectors(kind, consume)
    assert data.keys() == vector_map.keys()
    return data


def weights_and_ceiling(rows, keys):
    size = len(keys)
    assert size == len(set(keys)) and all(len(rows[k][1]) == size for k in keys)
    def rational(q):
        return fmpq(q.numerator, q.denominator)
    matrix = fmpq_mat([[rational(rows[k][1][j]) for k in keys] for j in range(size)])
    target = fmpq_mat([[0] for _ in range(size-1)] + [[-1]])
    coeff = matrix.solve(target)
    assert matrix * coeff == target and all(coeff[j, 0] >= 0 for j in range(size))
    delta = sum(rational(rows[k][0]) * coeff[j, 0] for j, k in enumerate(keys))
    multipliers = [F(int(w.numerator), int(w.denominator)) for w in coeff.entries()]
    return multipliers, T + F(int(delta.numerator), int(delta.denominator))


def exact_ceiling(rows, keys):
    return weights_and_ceiling(rows, keys)[1]


def run(vectors, output):
    with np.load(vectors, allow_pickle=False) as src:
        rays = {k: src[k] for k in src.files}
    assert len(rays) == 32
    upper = exact_ceiling(gather(rays), list(rays))
    assert upper < F(615790, 1000000)
    scale = 10**12
    floor = upper.numerator * scale // upper.denominator
    output.write_text(json.dumps(dict(vectors=len(rays), exact_equalities=32,
        lower_decimal=f"{floor//scale}.{floor%scale:012}",
        upper_decimal=f"{(floor+1)//scale}.{(floor+1)%scale:012}",
        certificate_family_upper="615790/1000000"), indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--vectors", type=Path, default=HERE / "ceiling-vectors.npz")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    run(args.vectors, args.output)
