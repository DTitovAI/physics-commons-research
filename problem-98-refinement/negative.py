"""A test vector on which one proposed local sum fails. Not a physical counterexample."""

from patch import *


def quad(A, v):
    # Split the integer matrix at 2**28, then dot with Python integers.
    a = A.copy()
    a.data //= 2**28
    b = A - a * (2**28)

    def term(m):
        assert (
            int(abs(m.data).max(initial=0))
            * int(np.diff(m.indptr).max())
            * int(abs(v).max())
            < 2**62
        )
        return sum(int(x) * int(y) for x, y in zip(v, m @ v, strict=True))

    return 2**28 * term(a) + term(b)


def test(tag, t=None, o=None, search=False, out=None):
    M, d, w, meta = matrix(tag, t, o)
    if search:
        D = sparse.diags(w ** (-0.5))
        X = D @ M.astype(float) @ D / d
        a, b = eigsh(
            X,
            k=1,
            which="SA",
            ncv=36,
            tol=1e-7,
            v0=np.random.default_rng(327).normal(size=len(w)),
        )
        print("estimate", tag, a[0], flush=True)
        v = b[:, 0] / np.sqrt(w)
        v = np.rint(4096 * v / max(abs(v))).astype(np.int64)
    else:
        ref = jsonload(out)
        assert all(ref[k] == value for k, value in meta.items())
        assert len(ref["vector"]) == len(w) and all(
            type(x) == int and abs(x) <= 4096 for x in ref["vector"]
        )
        v = np.asarray(ref["vector"], dtype=np.int64)
    norm = sum(int(x) ** 2 * int(y) for x, y in zip(v, w, strict=True))
    e = F(quad(M, v), norm * d)
    assert e < 0 and max(abs(v)) == 4096
    meta.update(energy=str(e), norm=norm, vector=v.tolist())
    if search:
        jwrite(out, meta)
    else:
        assert ref == meta
    print("verified negative expectation", tag, str(e), float(e), flush=True)
    return e


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    if len(sys.argv) > 1:
        test(sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]), True, Path(sys.argv[4]))
    else:
        test("123456789-3", out=R / "fifth.json.gz")
