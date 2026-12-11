"""Replay the two physical fragments with exact rational transfer coefficients."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import gcd, lcm
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy import sparse

from cells import H, NAMES, OLD, T, prove, sectors
from fine_gram import certify, controls

G = F(615783, 1000000)
LAMBDA = F(1, 50000)
SITE = [F(n, 10**9) for n in (2233, -2507, 4128, -6, -509, 9817, -8613, 505, -6048)]
assert sum(SITE) == F(-1, 1000000)
ANCHOR = [F(n, 100000) for n in (5701, 344, 1502, 9074, 1263, 4546, 4254, 4746)]


def weights(g, scale, onsite):
    a = ANCHOR[:4]
    b0, b1, va, vb = ANCHOR[4:]
    delta = g - T
    pats = [-scale * sum(v for j, v in enumerate(a) if p & (1 << j)) for p in range(1, 16)]
    face = [4 * delta / 3 - scale * b0, 2 * delta / 3 - scale * b1,
            -scale * va, -scale * vb, F(0), F(0), F(0), F(0)]
    return list(onsite) + pats + face + [delta]


def integer_matrix(raw, raw_den, wt, features, exchanges, x):
    pieces = []
    if raw is not None:
        pieces.append((F(1, raw_den), raw))
    for key, (matrix, den) in exchanges.items():
        q = x[NAMES.index(key)] / den
        if q and matrix.nnz:
            pieces.append((q, matrix))
    diagonal = [v / 2 for v in x[:24]]
    den = lcm(*(q.denominator for q, _ in pieces), *(q.denominator for q in diagonal))
    diag = np.array([int(q * den) for q in diagonal], dtype=np.int64)
    feature_bound = max(int(abs(features[:, :24]).max()), 1)
    max_entry = int(wt.max()) * feature_bound * sum(abs(int(z)) for z in diag)
    for coeff, mat in pieces:
        largest = max(abs(int(mat.data.min())), abs(int(mat.data.max())))
        max_entry += abs(int(coeff * den)) * largest
    assert max_entry < 2**62
    base = sparse.diags(wt * (features[:, :24] @ diag), format="csr", dtype=np.int64)
    for q, mat in pieces:
        base += int(q * den) * mat
    base.eliminate_zeros()
    base.sort_indices()
    common = gcd(den, int(np.gcd.reduce(base.data)))
    base.data //= common
    return base, den // common


def positive_integer_block(mat, directory):
    for shift in (26, 28, 25, 30, 24, 32):
        try:
            with TemporaryDirectory(dir=directory) as tmp:
                result = certify(mat, tmp, shift, tile=min(512, max(8, mat.shape[0])))
        except np.linalg.LinAlgError:
            continue
        if result["margin"] > 0:
            return result
    raise ArithmeticError(f"No certificate for block of order {mat.shape[0]}")


def run(output, scratch):
    from vacuum import test_parent
    from flint import fmpz_mat
    common = weights(G, LAMBDA, SITE)
    unit = weights(T, F(1), [F(0)] * 9)
    spec = json.loads((OLD / "bulk/bulk.json").read_text())
    parent = (OLD / "bulk" / spec["parent"]).read_bytes()
    assert sha256(parent).hexdigest() == spec["parent_sha256"]
    record = dict(g=str(G), h=str(H), gap=str(-sum(SITE)), scale=str(LAMBDA),
                  bulk_template_sha256=sha256((OLD / "bulk/bulk.json").read_bytes()).hexdigest(),
                  weights=dict(zip(NAMES, map(str, common), strict=True)),
                  vacuum_words=test_parent(json.loads(parent), T), controls=controls(), blocks={})
    for kind in ("seam", "bulk"):
        records = []
        def check(mask, parity, raw, raw_den, wt, occ, features, exchanges):
            mat, den = integer_matrix(raw, raw_den, wt, features, exchanges, common)
            dim = mat.shape[0]
            if kind == "seam":
                anchor, ad = integer_matrix(None, 1, wt, features, exchanges, unit)
                ratio = LAMBDA * den / ad
                assert (mat * ratio.denominator - anchor * ratio.numerator).nnz == 0
                coeffs = (-fmpz_mat(anchor.toarray().tolist())).charpoly().coeffs()
                assert all(v >= 0 for v in coeffs) and coeffs[0] > 0
                result = dict(order=dim, anchor_denominator=ad, determinant=str(coeffs[0]))
            else:
                result = positive_integer_block(mat, scratch)
            records.append(dict(mask=int(mask), parity=parity, denominator=den,
                                sha256=prove.block_fingerprint(mat, mask, parity, den), **result))
            print("certified", kind, mask, parity, dim, flush=True)
        sectors(kind, check)
        assert len(records) == 16
        assert sum(z["order"] for z in records) == (923 if kind == "seam" else 184754)
        record["blocks"][kind] = records
    output.write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--scratch", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    run(args.output, args.scratch)
