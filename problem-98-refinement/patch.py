"""Rational tests on compressions of the proposed 23-spin average at g=.63, h=.09."""

from arms import *
from exact import prove, TemporaryDirectory
from compression import hash_matrix
from math import lcm
from scipy.sparse.csgraph import connected_components
from hashlib import sha256
import json


def combine(data, coeff="coeff.json"):
    spec = jsonload(R / coeff)
    c = spec["numerators"]
    scale = spec["denominator"]
    assert (
        len(c) == len(data) == 11
        and sum(c) == scale
        and scale > 0
        and all(type(k) == int for k in c)
    )
    d = lcm(*(int(q) for p in data for _, q in p))
    terms = [
        (a, int(k) * (d // int(q))) for p, k in zip(data, c, strict=True) for a, q in p
    ]
    assert sum(abs(k) * int(abs(a.data).max(initial=0)) for a, k in terms) < 2**62
    M = sum(a * k for a, k in terms).tocsr()
    M.eliminate_zeros()
    M.sort_indices()
    assert M.dtype == np.int64 and not (M - M.T).nnz
    return M, 2 * d * scale


def get(key, t, o):
    j, mask = (key.split("-") + [None])[:2]
    return prepare(j, int(mask) if mask else None, t, o)


def matrix(tag, t=None, o=None, coeff="coeff.json"):
    a, w, st = get(tag, t, o)
    M, d = combine(a, coeff)
    meta = dict(
        tag=tag,
        order=len(w),
        denominator=d,
        sha256=hash_matrix(M, d),
        states=sha256(st.astype(">i8").tobytes()).hexdigest(),
    )
    return M, d, w, meta


def check(M, d, w, meta, tmp):
    scale = 10**6
    n = M.shape[0]
    q = M.copy()
    q.data //= scale
    r = int(np.diff(M.indptr).max())
    q -= r * sparse.eye(n, format="csr", dtype=np.int64)
    q.eliminate_zeros()
    q.sort_indices()
    assert d % scale == 0 and q.dtype == np.int64
    err = M - scale * q
    assert int(abs(err.data).max()) * (r + 2) < 2**61
    assert (2 * err.diagonal() - np.asarray(abs(err).sum(1)).ravel()).min() >= 0
    m, lab = connected_components(q, directed=False)
    parts = []
    for j in range(m):
        ix = np.flatnonzero(lab == j)
        block = q[ix, :][:, ix].tocsr()
        print(meta["tag"], j, "of", m, "dimension", len(ix), flush=True)
        cert = prove.certify_part(block, tmp)
        assert cert.get("margin", cert.get("min_integer_margin")) > 0
        parts.append(cert)
    assert sum(x.get("n", x.get("order")) for x in parts) == n
    meta.update(
        quotient=scale,
        max_row_count=r,
        lower_hash=hash_matrix(q, d // scale),
        proofs=parts,
    )
    return meta


def run(dest, tmp, t=None, o=None):
    if not __debug__:
        raise RuntimeError("enable assertions")
    d = dict(
        coefficients=jsonload(R / "coeff.json"),
        inputs=[sha256(p.read_bytes()).hexdigest() for p in paths],
        checks=[],
    )
    for tag in ["L", "H", "12345678", "12345679"]:
        d["checks"].append(check(*matrix(tag, t, o), tmp))
        jwrite(dest, d)
    print("certified four tests")


if __name__ == "__main__":
    with TemporaryDirectory() as work:
        run(Path(sys.argv[1]), Path(work), *map(Path, sys.argv[2:]))
