"""Approximate Ritz iteration with stored eigenvectors. No positivity claim is made here."""

import engine
from engine import *
from scipy.linalg import eigh_tridiagonal


def fast(bl, dg, c, steps, rand, keep=3):
    t = now()
    m = bl.matrix(dg, c)
    n = bl.n
    tt = now()
    matargs = fargs(bl.data, bl.col, bl.ptr)

    def mv(v, z):
        engine.lib.step(n, *matargs, *fargs(v, z))

    # Warm Lanczos. Keep recent vectors to find combinations of distinct low modes.
    vec = bl.prev + rand * bl.rng.standard_normal(n) / np.sqrt(n)
    V = np.empty((steps + 1, n))
    V[0] = vec / np.linalg.norm(vec)
    a, b = np.empty(steps), np.empty(steps)
    for j in range(steps):
        z = V[j + 1]
        mv(V[j], z)
        if j:
            z -= b[j - 1] * V[j - 1]
        a[j] = V[j] @ z
        z -= a[j] * V[j]
        b[j] = np.linalg.norm(z)
        if b[j] < 1.0e-12:
            steps = j + 1
            break
        z /= b[j]
    w, r = eigh_tridiagonal(
        a[:steps],
        b[: steps - 1],
        select="i",
        select_range=(0, min(1, steps - 1)),
        check_finite=False,
    )
    candidates = r.T @ V[:steps]
    if hasattr(bl, "store"):
        candidates = np.vstack((candidates, bl.store))
    # Check the actual Rayleigh quotient even in case of loss of orthogonality.
    qq = np.linalg.eigh(candidates @ candidates.T)
    good = qq[0] > 1.0e-8
    Y = (qq[1][:, good].T / np.sqrt(qq[0][good])[:, None]) @ candidates
    W = np.empty_like(Y)
    for u, v in zip(Y, W):
        mv(u, v)
    ew, ev = np.linalg.eigh(Y @ W.T)
    bl.store = ev[:, :keep].T @ Y
    bl.prev = bl.store[0]
    bl.res = np.linalg.norm(ev[:, 0] @ W - ew[0] * bl.prev)
    ts = now()
    gr = bl.gradient(bl.prev, bl.prev, c.shape)
    bl.stamp = np.array([tt - t, ts - tt, now() - ts])
    return ew[0], gr


class FastModel(Model):
    def __init__(self, *args, threads=4, **kwargs):
        super().__init__(*args, **kwargs)
        self.pool = ThreadPoolExecutor(threads)

    def sweep(self, x, steps, rand=0.02, chosen=None):
        c = self.coefs(x[1:])
        blocks = self.bl if chosen is None else chosen

        def one(bl):
            v, gr = fast(bl, x[0], c, steps, rand)
            cut = self.cut(gr)
            assert abs(v - cut[0] - cut[1:] @ x) < 1e-6, (v, cut[0] + cut[1:] @ x)
            return v, cut

        ev, cuts = zip(*self.pool.map(one, sorted(blocks, key=lambda b: -b.n)))
        return np.array(ev), np.stack(cuts)


if __name__ == "__main__":
    stem = Path(sys.argv[1])
    raw = jsonload(PRE / "bulk-search.json.gz")
    m = FastModel(stem / "cache", raw)
    x = np.array(raw["vector"])
    for steps in (75, 40, 26, 26, 26, 26, 75, 150):
        t = now()
        v, A = m.sweep(x, steps, 0.08 if steps == 75 else 0.004)
        print(
            steps,
            now() - t,
            v.min(),
            v.max(),
            max(b.res for b in m.bl),
            np.round(m.bl[-1].stamp, 3),
            flush=True,
        )
