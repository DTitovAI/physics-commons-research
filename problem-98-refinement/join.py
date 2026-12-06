"""Check whether superpositions of two individually positive projections can defeat the local trial."""

from patch import *
from negative import quad
from projection import transform
import engine
from engine import fargs


def joint(tag, t, o):
    inds = tag.split("-")[0]
    keep = [int(x) for x in inds]
    assert 7 in keep and 2 in keep and 0 not in keep and 10 not in keep
    a, w, st = get(tag, t, o)
    M, d = combine(a, "six.json")
    del a
    b0 = ((st >> (2 * keep.index(7))) & 3) != 0
    b1 = ((st >> (2 * keep.index(2))) & 3) != 0
    z = np.flatnonzero(~b0 & ~b1)
    left = np.flatnonzero(b0)
    # The right basis consists of reflected left vectors, phases included.
    # No matrix element can connect left and right. Each half omits an entire upper dimer.
    p = Patch(load_json(paths[-1]))
    for direction, out in zip(p.orientations, (7, 0), strict=True):
        covered = {transform(q, direction) for group in p.original for q in group}
        assert covered.isdisjoint(p.pairs[out])
    for path in paths:
        assert Patch(load_json(path)).original == p.original
    rev = [p.pairs.index(mapped(g, MIRROR)) for g in p.pairs]
    assert rev == [7, 8, 10, 3, 4, 5, 6, 0, 1, 9, 2]
    center = st[z]
    bits = center & (1 << (2 * len(keep)))
    sign = np.ones(len(z), np.int64)
    for i, g in enumerate(p.pairs):
        code = (
            (center >> (2 * keep.index(i))) & 3
            if i in keep
            else np.zeros(len(z), dtype=int)
        )
        if tuple(transform(q, MIRROR) for q in g) != tuple(sorted(mapped(g, MIRROR))):
            sign[code == 0] *= -1
        if rev[i] in keep:
            bits |= code << (2 * keep.index(rev[i]))
        else:
            assert not code.any()
    assert np.all(np.diff(center) > 0)
    loc = np.searchsorted(center, bits)
    assert np.array_equal(center[loc], bits) and np.array_equal(w[z], w[z][loc])
    P = sparse.csr_matrix((sign, (loc, np.arange(len(z)))), shape=(len(z), len(z)))
    assert not (P - P.T).nnz and not (P @ P - sparse.eye(len(z), dtype=np.int64)).nnz
    Z = M[z, :][:, z]
    L = M[left, :][:, left]
    J = M[z, :][:, left]
    K = P @ J
    assert not (P @ Z @ P - Z).nnz
    block = sparse.bmat([[Z, J, K], [J.T, L, None], [K.T, None, L]], format="csr")
    return block, d, np.r_[w[z], w[left], w[left]]


def explore(tag, t, o):
    M, d, w = joint(tag, t, o)
    M.sort_indices()
    V = sparse.diags(w ** (-0.5))
    A = (V @ M.astype(float) @ V / d).tocsr()

    def op(y):
        y = np.ascontiguousarray(y)
        v = np.empty_like(y)
        engine.lib.step(len(y), *fargs(A.data, A.indices, A.indptr, y, v))
        return v - 0.1 * y

    e, v = eigsh(
        LinearOperator(A.shape, matvec=op, dtype=float),
        which="SA",
        k=1,
        tol=1e-6,
        ncv=35,
        v0=np.random.default_rng(289).normal(size=len(w)),
    )
    a = v[:, 0] / np.sqrt(w)
    u = np.rint(a * 4096 / max(abs(a))).astype(np.int64)
    y = F(quad(M, u), d * sum(int(i) ** 2 * int(j) for i, j in zip(u, w, strict=True)))
    print("joint", tag, len(w), e[0] + 0.1, float(y), flush=True)
    if y < 0:
        jwrite(
            R / ("join-" + tag + ".gz"),
            dict(tag=tag, vector=u.tolist(), sha256=hash_matrix(M, d), energy=str(y)),
        )


if __name__ == "__main__":
    t, o = map(Path, sys.argv[1:3])
    engine.init(t)
    for tag in sys.argv[3:]:
        explore(tag, t, o)
