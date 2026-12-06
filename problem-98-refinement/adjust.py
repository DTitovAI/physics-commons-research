"""A transfer between two congruent occupied triples. Tests on individual vectors and subspaces."""

from merged import *
from seam_proof import signature
from links import TAG


def weights(st, tag):
    p = Patch(load_json(paths[-1]))
    m = [int(j, 16) for j in tag]
    rev = [p.pairs.index(mapped(g, MIRROR)) for g in p.pairs]
    first = (0, 3, 7)
    second = (2, 5, 10)
    assert signature(p.pairs, first) == signature(p.pairs, second)
    for a in (first, second):
        assert sorted(rev[i] for i in a) == list(a)
        for S in (set(range(1, 10)), {1, 2, 3, 4, 6, 8, 9, 10}, {0, 4, 5, 7}):
            assert not set(a) <= S

    def hit(ids):
        r = np.ones(len(st), np.int64)
        for i in ids:
            if i not in m:
                return np.zeros(len(st), np.int64)
            r *= ((st >> (2 * m.index(i))) & 3) != 0
        return r

    return hit(first) - hit(second)


def assess(M, d, w, st, tag, v):
    r = weights(st, tag)
    assert len(v) == M.shape[0] == len(w) == len(st) and max(abs(v)) <= 4096
    n = int((v * v) @ w)
    intercept = F(quad(M, v), n * d)
    slope = F(int((v * v * w) @ r), n)
    print(
        tag,
        "intercept",
        float(intercept),
        "slope",
        float(slope),
        "zero",
        float(-intercept / slope) if slope else "none",
        flush=True,
    )
    return intercept, slope


def load(t, tag):
    fn, df = ("allarms", "allmeta") if tag == TAG else (tag, tag + "-d")
    M = sparse.load_npz(t / (fn + ".npz"))
    data = np.load(t / (df + ".npz"))
    return M, int(data["d"]), data["w"], data["st"]


def run(t, tag, coeffs):
    engine.init(t)
    M, d, w, st = load(t, tag)
    x = weights(st, tag)
    W = sparse.diags(w ** (-0.5))
    A = (W @ M.astype(float) @ W / d).tocsr()
    A.sort_indices()
    seed = np.random.default_rng(283)
    old = R / ("failure-" + tag + ".gz")
    if old.is_file():
        v = np.array(jsonload(old)["vector"], dtype=np.int64)
        assess(M, d, w, st, tag, v)
    for c in coeffs:

        def mv(y):
            y = np.ascontiguousarray(y)
            r = np.empty_like(y)
            engine.lib.step(len(y), *fargs(A.data, A.indices, A.indptr, y, r))
            return r + q * y

        q = float(c) * x - 0.08
        e, V = eigsh(
            LinearOperator(A.shape, matvec=mv, dtype=float),
            which="SA",
            k=1,
            tol=5e-6,
            ncv=34,
            v0=seed.normal(size=len(w)),
        )
        u = V[:, 0] / np.sqrt(w)
        v = np.rint(4096 * u / max(abs(u))).astype(np.int64)
        intercept, slope = assess(M, d, w, st, tag, v)
        print(
            "test", tag, str(c), e[0] + 0.08, float(intercept + slope * c), flush=True
        )
        if intercept + slope * c < 0:
            jwrite(
                t
                / (
                    "shift-"
                    + tag
                    + "-"
                    + str(c.numerator)
                    + "_"
                    + str(c.denominator)
                    + ".gz"
                ),
                dict(
                    tag=tag,
                    intercept=str(intercept),
                    slope=str(slope),
                    vector=v.tolist(),
                    sha256=hash_matrix(M, d),
                ),
            )


if __name__ == "__main__":
    run(Path(sys.argv[1]), sys.argv[2], list(map(F, sys.argv[3:])))
