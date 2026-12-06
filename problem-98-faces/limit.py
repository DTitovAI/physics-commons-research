"""Test a two-template extension at the actual couplings with exact Rayleigh numerators."""

from replay import (
    physical,
    ROOT,
    prove,
    ov,
    F,
    read_spec,
    digest,
    jsonload,
    jwrite,
    np,
    Path,
)
from scipy.sparse.linalg import eigsh
import argparse
import json


class Done(Exception):
    pass


def extract(name):
    spec, rec = read_spec(ROOT / name)
    # Restore the unpenalized, undamped local term, without subtracting a gap.
    spec.update(
        square_masks=[], per_square_penalty="0", per_dimer_lift="0", coherence="1"
    )
    data = {}

    def grab(mask, state, mat, q):
        if mask != 2:
            return
        # The local mark is diagonal in the coupled dimer basis. Keep both parities.
        data.update(state=state, m=mat, den=q, record=rec, groups=spec["groups"])
        raise Done

    original = ov.make
    ov.make = lambda rec, g: physical.explicit_physical(rec, g, F(9, 100))
    try:
        ov.verify(spec, rec, False, sector_observer=grab)
    except Done:
        return data
    finally:
        ov.make = original
    raise ValueError("requested sector missing")


def cross_parts(d):
    # This split is made before the signed flip reduction.
    state, A, rec = d["state"], d["m"], d["record"]
    hit = np.ones(len(state), dtype=bool)
    for i in (2, 3, 4, 5, 6, 8):
        hit &= ((state >> (2 * i)) & 3) != 0
    assert sum(1 << i for i in (2, 3, 4, 5, 6, 8)) == 380
    diff = hit[A.indices] != np.repeat(hit, np.diff(A.indptr))
    across = A.copy()
    across.data[~diff] = 0
    across.eliminate_zeros()
    same = A - across
    return list(
        zip(
            prove.spin_flip_blocks(same, state, rec),
            prove.spin_flip_blocks(across, state, rec),
            strict=True,
        )
    )


def integer_form(matrix, x):
    assert matrix.shape == (len(x), len(x)) and (matrix - matrix.T).nnz == 0
    z = matrix.tocoo()
    return sum(
        int(a) * x[r] * x[c] for r, c, a in zip(z.row, z.col, z.data, strict=True)
    )


def verify(dest, generate=False):
    prove.enable()
    a, b = extract("edge"), extract("coherence")
    assert np.array_equal(a["state"], b["state"]) and a["groups"] == b["groups"]
    mats = [cross_parts(d) for d in (a, b)]
    counts = [int(d["den"]) for d in (a, b)]
    assert counts[0] == counts[1] and counts[0] > 0
    if generate:
        vv = []
        for t in (0, -1):
            M = sum(
                w * (pairs[0][0] + (2 / 3) * pairs[0][1]).astype(float) / q
                for w, pairs, q in zip((t, 1 - t), mats, counts, strict=True)
            )
            _, v = eigsh(
                M,
                k=1,
                which="SA",
                tol=3e-6,
                ncv=40,
                v0=np.random.default_rng(922).normal(size=M.shape[0]),
            )
            vv.append(np.rint(v[:, 0] * 100000).astype(int).tolist())
        jwrite(dest, dict(mask=2, parity=1, vectors=vv))
    v = jsonload(dest)
    assert v["mask"] == 2 and v["parity"] == 1 and len(v["vectors"]) == 2
    out = dict(
        file_sha256=digest(dest),
        mask=2,
        parity=1,
        dimension=4719,
        denominator=counts[0],
        interval=["57/100", "1"],
        tests=[],
    )
    for sign, x in zip((1, -1), v["vectors"], strict=True):
        assert all(type(c) is int for c in x) and len(x) == 4719
        (a, b), (c, d) = [
            (integer_form(p[0][0], x), integer_form(p[0][1], x)) for p in mats
        ]
        # For the two half-lines of real affine coefficients, test both endpoints in r.
        for r in (F(57, 100), F(1)):
            assert c + r * d < 0 and sign * ((a - c) + r * (b - d)) < 0
        out["tests"].append(
            dict(sign_of_edge_weight=sign, edge=[a, b], coherence=[c, d])
        )
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser()
    p.add_argument("report", type=Path)
    p.add_argument("--generate", action="store_true")
    a = p.parse_args()
    out = verify(ROOT / "common.json.gz", a.generate)
    print(json.dumps(out, indent=2))
    a.report.write_text(json.dumps(out, indent=2) + "\n")
