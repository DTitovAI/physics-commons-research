"""Certify or falsify selected compressions of an unlifted physical 23-spin parent."""

from mixed_test import *
from verify import prove
from math import lcm
from hashlib import sha256
from barrier import row as exact_row
import tempfile, resource, time


def combine(g, data):
    a, w, h, st = g
    c = data["coeff"]
    scale = data["denominator"]
    assert len(c) == len(a) == 8 and sum(c) == scale and all(type(v) == int for v in c)
    denom = lcm(*(int(d) for pair in a for m, d in pair))
    terms = [
        (m, v * (denom // int(d)))
        for pair, v in zip(a, c, strict=True)
        for m, d in pair
    ]
    assert sum(abs(int(v)) * int(abs(m.data).max()) for m, v in terms) < 2**62
    A = sum(int(v) * m for m, v in terms)
    A = A.tocsr()
    A.eliminate_zeros()
    A.sort_indices()
    assert A.dtype == np.int64 and not (A - A.T).nnz
    return A, 2 * scale * denom


def hash_matrix(A, d):
    h = sha256(str((A.shape, d)).encode())
    for t in (A.indptr, A.indices, A.data):
        h.update(np.asarray(t, dtype=">i8").tobytes())
    return h.hexdigest()


def certify(g, data, t):
    A, d = combine(g, data)
    q = 10**6
    M = A.copy()
    M.data //= q
    m = int(np.diff(A.indptr).max())
    M -= m * sparse.eye(A.shape[0], format="csr", dtype=np.int64)
    M.eliminate_zeros()
    assert d % q == 0 and M.dtype == np.int64
    # Every off-diagonal error is in [0,q), the diagonal error is at least q*m.
    R = A - q * M
    assert (2 * R.diagonal() - np.asarray(abs(R).sum(1)).ravel()).min() >= 0
    print("testing", A.shape[0], d, m, flush=True)
    start = time.monotonic()
    result = prove.certify_part(M, t)
    return dict(
        order=A.shape[0],
        denominator=d,
        sha256=hash_matrix(A, d),
        coarsening=q,
        max_row_terms=m,
        reduced_sha256=hash_matrix(M, d // q),
        positive_check=result,
        seconds=round(time.monotonic() - start, 2),
        peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        * (1 if sys.platform == "darwin" else 1024),
    )


def disprove(g, data):
    m, w, h, st = g
    A, d = combine(g, data)
    Q = sparse.diags(w ** (-0.5))
    _, y = eigsh(
        Q @ A.astype(float) @ Q / d,
        k=1,
        which="SA",
        tol=1.0e-7,
        v0=np.random.default_rng(419).normal(size=len(w)),
    )
    u = y[:, 0] / np.sqrt(w)
    v = np.rint(4096 * u / abs(u).max()).astype(np.int64)
    z = (
        sum(c * f for c, f in zip(data["coeff"], exact_row(m, w, v), strict=True))
        / data["denominator"]
    )
    print("test of mixed trial", float(z), flush=True)
    if z < 0:
        return dict(energy=str(z), witness=v.tolist(), sha256=hash_matrix(A, d))


def run(gs, data, t, out):
    r = dict(coeff=data["coeff"], denominator=data["denominator"], blocks=[])
    for g, _ in gs:
        r["blocks"].append(certify(g, data, t))
        jwrite(out, r)
        print("verified", r["blocks"][-1]["order"], flush=True)
    return r


def compare(fresh, archived):
    for key in ("coeff", "denominator"):
        assert fresh[key] == archived[key]
    assert [b["order"] for b in fresh["blocks"]] == [6434, 125, 24309]
    for b, c in zip(fresh["blocks"], archived["blocks"], strict=True):
        for k in (
            "order",
            "denominator",
            "sha256",
            "coarsening",
            "max_row_terms",
            "reduced_sha256",
        ):
            assert b[k] == c[k]
        for part in [b, c]:
            p = part["positive_check"]
            assert p.get("min_integer_margin", p.get("margin", 0)) > 0


def negative(g, d):
    from pencil import jsonload

    w = jsonload(ROOT / "opposite.json.gz")
    A, den = combine(g, d)
    assert hash_matrix(A, den) == w["sha256"]
    assert len(w["witness"]) == 24309 and all(
        type(q) == int and abs(q) <= 4096 for q in w["witness"]
    )
    v = np.asarray(w["witness"], dtype=np.int64)
    e = (
        sum(c * a for c, a in zip(d["coeff"], exact_row(g[0], g[1], v), strict=True))
        / d["denominator"]
    )
    assert e == F(w["energy"]) < 0
    print(
        "verified negative expectation on the fourth projection", float(e), flush=True
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    from arm import projected, SECOND

    t = Path(sys.argv[1])
    t.mkdir(parents=True, exist_ok=True)
    assert (t / "compression.json").resolve() != (ROOT / "compression.json").resolve()
    gs = more()
    d = load_json(ROOT / "combination.json")
    original = prove.verify_disk_gram
    prove.verify_disk_gram = lambda *a, **kw: original(*a, **kw, tile=512)
    r = run(gs, d, t, t / "compression.json")
    compare(r, load_json(ROOT / "compression.json"))
    del gs
    negative(projected(SECOND, None), d)
