"""Negative controls and an independent finite test of the local attenuation rule."""

from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as F
from copy import deepcopy
from itertools import product
import json
import numpy as np
from scipy import sparse
from replay import ROOT, attenuate, edge_orbit, read_spec
from checks import reports


def must_fail(f):
    try:
        f()
    except AssertionError:
        return
    raise AssertionError("negative control accepted")


def flags():
    # All occupation strings, three choices of triplet component at each occupied site.
    p = np.arange(512, dtype=np.int64)
    row = np.repeat(p, 9)
    col = row ^ (1 << np.tile(np.arange(9), len(p)))
    A = sparse.coo_matrix(
        (np.ones(len(row), dtype=np.int64), (row, col)), shape=(512, 512)
    ).tocsr()
    with_mark = np.array([all((v >> j) & 1 for j in (2, 3, 4, 5, 6, 8)) for v in p])
    for t in (1, 2, 3):
        states = sum((t * ((p >> j) & 1)) << (2 * j) for j in range(9))
        m, q = attenuate(A, states, 1, 380, F(1, 2))
        # The sign-flip mixture equals (3 A + U A U)/4.
        u = sparse.diags(np.where(with_mark, -1, 1), dtype=np.int64)
        assert q == 2 and (2 * m - 3 * A - u @ A @ u).nnz == 0
        assert (m != A * 2).nnz == 12 * 8
    print("All single-bit transitions and three triplet encodings checked.")


def test():
    flags()
    spec, rec = read_spec(ROOT / "edge")
    G = tuple(tuple(map(tuple, g)) for g in spec["groups"])
    bad = list(G)
    bad[2], bad[0] = bad[0], bad[2]
    must_fail(lambda: edge_orbit(bad, 9, [380]))
    docs = {
        n: json.loads((ROOT / n / "proof.json").read_text())
        for n in ("edge", "coherence")
    }
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        for name in docs:
            (path / name).mkdir()
            (path / name / "proof.json").write_text(json.dumps(docs[name]))

        def reject(name, f):
            p = path / name / "proof.json"
            r = deepcopy(docs[name])
            f(r)
            p.write_text(json.dumps(r))
            must_fail(lambda: reports(path))
            p.write_text(json.dumps(docs[name]))

        reports(path)
        reject("coherence", lambda r: r.update(coherence="1"))
        reject("edge", lambda r: r.update(penalty_per_incidence="5/4"))
        reject("edge", lambda r: r["blocks"][-1].update(parity=1))
        reject(
            "coherence",
            lambda r: r["blocks"][-1]["proofs"][0].update(min_integer_margin=0),
        )
        reject("coherence", lambda r: r.update(full_positivity=False))
    print(
        "Rejected a wrong shape, multiplier, penalty, parity, zero margin and hash-only report."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    test()
