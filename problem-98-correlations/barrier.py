"""Check a separating ensemble for affine combinations of fixed, unlifted cells."""

from fractions import Fraction as F
from hashlib import sha256
import argparse
import numpy as np
from scipy import sparse
from scipy.optimize import linprog
from scipy.sparse.linalg import eigsh
from pencil import PRE, PREV, HERE, enable, jsonload, jwrite, load_json, joined
from projection import Patch, projected_matrix, TARGET, mapped, MIRROR
from test_extrapolation import exact_expectation
from verify import explicit_physical


def target_parent(path, spec):
    pp = path.parent / spec["parent"]
    assert sha256(pp.read_bytes()).hexdigest() == spec["parent_sha256"]
    rec = load_json(pp)
    if "damping" in spec:
        # Restore the physical directed triangles. Keep this solution's redistribution.
        assert path.parent.name == "nine"
        src = load_json(HERE / "energy" / "bulk-parent.json")
        indices = [
            k
            for k, o in enumerate(rec["operators"])
            if not (o[0] == "p" and o[-1] == 2)
        ]
        assert len(indices) + 8 == len(rec["operators"])
        rec["operators"] = [rec["operators"][k] for k in indices]
        nums = [rec["rational_certificate"]["numerators"][k] for k in indices]
        orig = src["rational_certificate"]["numerators"]
        assert (
            len(nums) == len(orig)
            and src["rational_certificate"]["denominator"]
            == rec["rational_certificate"]["denominator"]
        )
        for j, op in enumerate(rec["operators"]):
            if op[0] == "p":
                assert src["operators"][j] == op
                nums[j] = orig[j]
        rec["rational_certificate"]["numerators"] = nums
    rec = joined.physical_record(rec, TARGET)
    explicit_physical(rec, TARGET, F(9, 100))
    return rec


def matrices():
    enable()
    paths = [
        PREV / "unrestricted.json",
        PREV / "target-energy.json",
        PRE / "bulk.json",
        HERE / "bulk" / "bulk.json",
        HERE / "energy" / "bulk.json",
        HERE / "nine" / "bulk.json",
    ]
    result = []
    hashes = []
    kept = [1, 2, 3, 6, 8, 9, 10]
    for p in paths:
        spec = load_json(p)
        assert not spec["square_masks"]
        hashes.append(sha256(p.read_bytes()).hexdigest())
        patch = Patch(spec)
        rec = target_parent(p, spec)
        assert all(patch.pairs[i][0][2] == 0 for i in kept)
        assert {mapped(patch.pairs[i], MIRROR) for i in kept} == {
            patch.pairs[i] for i in kept
        }
        assert all(q[0][2] == 0 for q in patch.single)
        pair = []
        for sym in patch.orientations:
            st, matrix, den, ww = projected_matrix(spec, rec, TARGET, patch, sym, kept)
            if not result and not pair:
                states, weights = st, ww
                basis_groups = patch.pairs, patch.single
            assert basis_groups == (patch.pairs, patch.single)
            assert (
                len(st) == 6434
                and np.array_equal(st, states)
                and np.array_equal(ww, weights)
            )
            pair.append((matrix, den))
        result.append(pair)
        print("Assembled", p.parent.name, p.name, flush=True)
    return (
        result,
        weights,
        dict(
            kept=kept,
            dimension=len(states),
            certificate_hashes=hashes,
            state_hash=sha256(states.astype(">i8").tobytes()).hexdigest(),
        ),
    )


def row(mats, weights, v):
    assert len(v) == len(weights) and np.max(np.abs(v)) <= 4096
    norm = sum(int(a) ** 2 * int(w) for a, w in zip(v, weights, strict=True))
    assert norm > 0
    return [
        sum(F(exact_expectation(m, v), 2 * d * norm) for m, d in pair) for pair in mats
    ]


def separate(rows, ids):
    import sympy as sp

    mat = sp.Matrix(
        [[1 for k in ids]]
        + [[rows[k][j] - rows[k][0] for k in ids] for j in range(1, len(rows[0]))]
    )
    if mat.rank() != len(ids):
        return None
    try:
        sol = mat.solve(sp.Matrix([1] + [0] * (mat.rows - 1)))
    except ValueError:
        return None
    w = [F(int(t.p), int(t.q)) for t in sol]
    if min(w) < 0 or sum(w) != 1:
        return None
    vals = [sum(rows[k][j] * v for k, v in zip(ids, w)) for j in range(len(rows[0]))]
    if max(vals) >= 0 or len(set(vals)) != 1:
        return None
    return w, vals[0]


def discover(mats, weights, meta):
    norm = sparse.diags(weights ** (-0.5))
    cells = [
        norm @ sum(m.astype(float) / (2 * d) for m, d in pair) @ norm for pair in mats
    ]
    rng = np.random.default_rng(598)
    rows = []
    vectors = []
    x = np.zeros(len(mats))
    x[-1] = 1
    for it in range(110):
        op = sum(a * m for a, m in zip(x, cells))
        val, w = eigsh(
            op, k=1, which="SA", tol=2.0e-9, v0=rng.normal(size=len(weights))
        )
        vec = w[:, 0] / np.sqrt(weights)
        v = np.rint(vec * (4096 / max(abs(vec)))).astype(np.int64)
        vectors.append(v)
        rows.append(row(mats, weights, v))
        a = np.asarray(rows, dtype=float)
        opt = linprog(
            [-1] + [0] * (len(x) - 1),
            A_ub=np.c_[np.ones(len(a)), a[:, 0, None] - a[:, 1:]],
            b_ub=a[:, 0],
            bounds=[(None, None)] + [(-500.0, 500.0)] * (len(x) - 1),
            method="highs",
        )
        assert opt.success
        x = np.r_[1 - sum(opt.x[1:]), opt.x[1:]]
        print(it, val[0], -opt.fun, max(abs(x)), flush=True)
        if opt.fun > 0:
            ids = np.flatnonzero(-opt.ineqlin.marginals > 1e-11)
            sep = separate(rows, ids)
            if sep:
                w, ee = sep
                return dict(
                    meta,
                    coefficients=[vectors[j].tolist() for j in ids],
                    probabilities=list(map(str, w)),
                    expected_local_energy=str(ee),
                    rows=[list(map(str, rows[j])) for j in ids],
                )
    raise RuntimeError("Separation was not found")


def check(mats, weights, meta, data):
    assert all(data[k] == v for k, v in meta.items())
    mass = [F(v) for v in data["probabilities"]]
    assert min(mass) > 0 and sum(mass) == 1
    rows = [
        row(mats, weights, np.asarray(v, dtype=np.int64)) for v in data["coefficients"]
    ]
    assert len(rows) == len(mass) and data["rows"] == [list(map(str, r)) for r in rows]
    values = [
        sum(a * r[j] for r, a in zip(rows, mass, strict=True)) for j in range(len(mats))
    ]
    assert len(set(values)) == 1 and values[0] == F(data["expected_local_energy"]) < -F(
        78, 100000
    )
    print(
        "All six expectations identical and negative",
        float(values[0]),
        "with",
        len(rows),
        "vectors",
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ap = argparse.ArgumentParser()
    ap.add_argument("--discover", action="store_true")
    a = ap.parse_args()
    detail = matrices()
    path = HERE / "barrier.json.gz"
    if a.discover:
        jwrite(path, discover(*detail))
    check(*detail, jsonload(path))
