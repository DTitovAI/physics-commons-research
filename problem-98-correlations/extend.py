"""Add symmetrized products to the Rayleigh oracle and expose the extra gradients."""

from quadratics import *
from vertical import verticalize
import engine


class Auxiliary:
    def __init__(self, terms, y):
        self.z = terms
        self.target = y
        self.args = fargs(*terms)
        self.coeff = np.zeros(len(y))

    def fill(self, out):
        engine.lib.fill(len(self.z[-1]), *self.args, *fargs(self.coeff, out))

    def gradient(self, q):
        self.target.fill(0.0)
        engine.lib.grad(len(self.z[-1]), *self.args, *fargs(q, self.target))


def register(bl, folder, kind, orbs, ids, f):
    # Matrices are cached by shape, occupancy sector and spin-flip parity.
    cache = folder / f"prod-{kind}-{bl.tag}.bin"
    n = bl.n
    if not cache.exists():
        start = now()
        idx = bl.src >> f
        loc = np.searchsorted(idx, np.arange(idx.max() + 2))
        assert np.all(np.diff(idx) >= 0)
        Z = {}
        for key, e in ids.items():
            sl = slice(loc[e], loc[e + 1]) if e <= idx.max() else slice(0, 0)
            Z[key] = compress(bl.__dict__, sl)
        inv = sparse.diags(1.0 / bl.scale)
        tmp = {a: v @ inv for a, v in Z.items()}

        def calc(u, v):
            a = tmp[u] @ Z[v]
            a = ((a + a.T) * 0.5).tocsr()
            a.eliminate_zeros()
            return a

        union = bl.row.astype(np.int64) * n + bl.col
        fits = []
        ii = []
        vv = []
        # Products in the same orbit are centered in parameter space.
        for orb in orbs:
            for u, v in orb:
                mat = calc(u, v)
                a = np.repeat(np.arange(n, dtype=np.int64), np.diff(mat.indptr))
                fits.append((a * n + mat.indices).astype(np.int32))
                vv.append(mat.data)
        assert n * n < 1 << 31
        u = sparse.csr_matrix(
            (np.ones(len(union), dtype=np.int8), bl.col, bl.ptr), shape=(n, n)
        )
        for z in range(0, len(fits), 40):
            keys = np.concatenate(fits[z : z + 40])
            v = sparse.coo_matrix(
                (np.ones(len(keys), dtype=np.int16), (keys // n, keys % n)),
                shape=(n, n),
            ).tocsr()
            u = u + v
            u.data.fill(1)
        u.sort_indices()
        row = np.repeat(np.arange(n, dtype=np.int32), np.diff(u.indptr))
        keys = row * n + u.indices
        old = np.searchsorted(keys, union).astype(np.int32)
        js = np.repeat(np.arange(len(fits), dtype=np.int32), [len(a) for a in fits])
        dst = np.concatenate([np.searchsorted(keys, z).astype(np.int32) for z in fits])
        prod = (js, dst, np.concatenate(vv))
        rec = (row, u.indices, u.indptr, old, prod)
        with cache.with_suffix(".tmp").open("wb") as z:
            pickle.dump(rec, z, protocol=5)
        cache.with_suffix(".tmp").replace(cache)
        print(
            "products",
            bl.tag,
            n,
            "patterns",
            len(keys),
            "gradient",
            len(dst),
            "time",
            round(now() - start, 2),
            flush=True,
        )
    else:
        with cache.open("rb") as z:
            rec = pickle.load(z)
    row, col, ptr, old, prod = rec
    for nm in ("base", "data", "slope"):
        prev = getattr(bl, nm)
        val = np.zeros(len(row))
        val[old] = prev
        setattr(bl, nm, val)
    bl.di = old[bl.di]
    bl.dst = old[bl.dst]
    bl.row = row
    bl.col = col
    bl.ptr = ptr
    bl.terms = fargs(bl.src, bl.dst, bl.v)
    bl.prod_args = fargs(row, col)
    bl.aux.append(Auxiliary(prod, np.zeros(sum(map(len, orbs)))))
    bl.pg = np.empty(len(row))


def expand(m, kind, j=0):
    path = m.paths[j]
    d, orbs, ids, groups, f = calc(path, kind)
    for bl in sorted(m.mods[j].bl, key=lambda z: z.n):
        register(bl, path, kind, orbs, ids, f)
    m.orbs = orbs
    m.prodj = j
    m.qtags = np.repeat(np.arange(len(orbs)), [len(o) for o in orbs])
    m.qcount = np.bincount(m.qtags)
    m.num += len(m.qtags)
    m.raw.update(products=kind, quadratic_part=j)
    return m


class Enhanced(Joint):
    def qproj(self, v):
        return v - (np.bincount(self.qtags, weights=v) / self.qcount)[self.qtags]

    def weights(self, x):
        return super().weights(x[: len(self.tags) + 1])

    def qcoeff(self, x):
        return self.qproj(x[len(self.tags) + 1 :]) * self.qscale

    def sweep(self, x, steps, rand):
        cs = [sc.sub_sums(k, "down") for k in self.weights(x)]
        qcoeff = self.qcoeff(x)

        def call(bl):
            j = bl.j
            if bl.aux:
                bl.aux[0].coeff = qcoeff
            v, (base, slope, q) = fast(bl, x[0], cs[j], steps, rand)
            intercept = base + np.sum(q * self.offset[j])
            deriv = self.proj(self.maps[j].T @ q.ravel()) * self.coef
            if bl.aux:
                engine.lib.products(
                    len(bl.pg), *bl.prod_args, *fargs(bl.prev, bl.prev, bl.pg)
                )
                aux = bl.aux[0]
                aux.gradient(bl.pg)
                s = self.qproj(aux.target) * self.qscale
            else:
                s = np.zeros(len(qcoeff))
            cut = np.r_[intercept, slope, deriv, s]
            assert abs(cut[0] + cut[1:] @ x - v) < 1.0e-6, (cut[0] + cut[1:] @ x, v)
            return v, cut

        v, r = zip(*self.pool.map(call, self.bl))
        return np.array(v), np.stack(r)


def make(stem, name, kind, order, p, seed=None, h=None, vertical=False, qscale=1.0):
    folder = stem / name
    raw = optional_raw(folder) if seed is None else jsonload(seed)
    if h is None:
        h = (
            0.0
            if name == "planar-target"
            else (
                0.026
                if name == "weak-layer-target"
                else 0.033
                if name == "mirror"
                else 0.09
            )
        )
    m = Enhanced([folder], [raw], order, p, h=h)
    if vertical:
        verticalize(m)
    expand(m, kind)
    m.qscale = qscale
    m.raw.update(qscale=qscale)
    return m


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stem", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("name")
    p.add_argument("--kind", default="native")
    p.add_argument("--iters", type=int, default=500)
    p.add_argument("--steps", type=int, default=42)
    p.add_argument("--order", type=int, default=2)
    p.add_argument("--p", type=float, default=0.55)
    p.add_argument("--limit", type=int, default=130)
    p.add_argument("--nu", type=float, default=30.0)
    p.add_argument("--vertical", action="store_true")
    p.add_argument("--qscale", type=float, default=1.0)
    p.add_argument("--seed", type=Path)
    p.add_argument("--resume", type=Path)
    a = p.parse_args()
    m = make(
        a.stem,
        a.name,
        a.kind,
        a.order,
        a.p,
        seed=a.seed,
        vertical=a.vertical,
        qscale=a.qscale,
    )
    x = np.zeros(m.num + 1)
    if a.resume:
        r = jsonload(a.resume)
        v = r["vector"]
        x[: len(v)] = v
        assert all(
            r[k] == m.raw[k] for k in ("base", "h", "order", "center", "parents")
        )
    fit(m, x, a.iters, a.out, a.nu, 1.0, a.limit, a.steps)
