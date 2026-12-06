"""Ground-state stationarity over all translates of the directed triangle generator."""

from extend import *
import stationary as st
from collections import defaultdict
from fractions import Fraction as F


def recipes(rec, reference_g, reference_h):
    _, k = sc.pencil(rec)
    cases = defaultdict(list)
    for typ, pos, poly in st.identities():
        fac = {"p": reference_g, "q": F(1), "v": reference_h}[typ]
        if fac == 0:
            continue
        opts = st.images(poly, k)
        assert opts, (typ, pos)
        key = tuple(sorted(tuple(sorted(o.items())) for o in opts))
        cases[key].append(2 * fac)
    return [([dict(x) for x in key], sum(v)) for key, v in cases.items()]


def shiftedmatrices(k, bl, matrices):
    """Normalize exact integer congruences in the same basis as the sparse oracle."""
    groups = k.groups
    ns = bl.n
    u = sparse.csr_matrix(
        (np.ones(len(bl.row), dtype=np.int16), bl.col, bl.ptr), shape=(ns, ns)
    )
    parts = []
    for pp in matrices:
        e = LocalPencil(pp, {}, declared_groups=k.groups)
        assert set(e.active) <= set(k.active)
        e.active, e.passive = k.active, k.passive
        sts, (m, _) = e.matrices(bl.mask)
        if not m.nnz:
            parts.append((np.array([], dtype=np.int32), np.array([], float)))
            continue
        mat = spin_flip_blocks(m, sts, rec0)[int(bl.parity == -1)]
        D = sparse.diags(bl.norm)
        a = (D @ mat @ D / e.den[0]).tocsr()
        a.eliminate_zeros()
        keys = (
            np.repeat(np.arange(ns, dtype=np.int32), np.diff(a.indptr)) * ns + a.indices
        )
        parts.append((keys, a.data))
        z = a.copy()
        z.data = np.ones(len(z.data), dtype=np.int16)
        u = u + z
    u.sort_indices()
    row = np.repeat(np.arange(ns, dtype=np.int32), np.diff(u.indptr))
    keys = row * ns + u.indices
    old = np.searchsorted(keys, bl.row * ns + bl.col).astype(np.int32)
    src = np.repeat(np.arange(len(parts), dtype=np.int32), [len(x) for x, v in parts])
    dst = np.concatenate([np.searchsorted(keys, x).astype(np.int32) for x, v in parts])
    val = np.concatenate([v for x, v in parts])
    return row, u.indices, u.indptr, old, (src, dst, val)


def attach(m, ref_g, ref_h, scale):
    global rec0
    path = m.paths[0]
    rec0 = load_json(
        path / "parent.json" if path.name != "cache" else PRE / "bulk-parent.json"
    )
    g, k = sc.pencil(rec0)
    parts = recipes(rec0, F(str(ref_g)), F(str(ref_h)))
    mats = [mat for o, w in parts for mat in o]
    tags = np.repeat(np.arange(len(parts)), [len(o) for o, w in parts])
    co = np.repeat([float(w) / len(o) for o, w in parts], [len(o) for o, w in parts])
    counts = np.bincount(tags)
    m.ntags = tags
    m.ncount = counts
    m.nfactor = co
    m.statScale = scale
    m.normal_count = m.num
    m.num += 1 + len(tags)
    print(
        "commutator orbits",
        len(parts),
        "terms",
        len(mats),
        "weights",
        [(len(o), str(w)) for o, w in parts],
        flush=True,
    )
    m.raw.update(
        stationarity=True, reference_g=ref_g, reference_h=ref_h, stationary_scale=scale
    )
    for bl in sorted(m.bl, key=lambda b: b.n):
        cache = path / f"stat-{m.raw['products']}-{bl.tag}.bin"
        if not cache.exists():
            z = shiftedmatrices(k, bl, mats)
            with cache.with_suffix(".tmp").open("wb") as fp:
                pickle.dump(z, fp, protocol=5)
            cache.with_suffix(".tmp").replace(cache)
        else:
            with cache.open("rb") as fp:
                z = pickle.load(fp)
        row, col, ptr, old, prod = z
        assert max(prod[0]) < len(tags) and len(old) == len(bl.row)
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
        for aux in bl.aux:
            i, j, v = aux.z
            aux.z = (i, old[j], v)
            aux.args = fargs(*aux.z)
        bl.aux.append(Auxiliary(prod, np.zeros(len(tags))))
        bl.pg = np.empty(len(row))
    return m


class Stationary(Enhanced):
    def nproj(self, v):
        return v - (np.bincount(self.ntags, weights=v) / self.ncount)[self.ntags]

    def qcoeff(self, x):
        return super().qcoeff(x[: self.normal_count + 1])

    def ncoeff(self, x):
        return (
            self.nproj(x[self.normal_count + 1 : -1]) * self.statScale
            + self.nfactor * x[-1]
        )

    def sweep(self, x, steps, rand):
        cs = [sc.sub_sums(a, "down") for a in self.weights(x)]
        qa = self.qcoeff(x)
        na = self.ncoeff(x)

        def one(bl):
            j = bl.j
            bl.aux[0].coeff = qa
            bl.aux[1].coeff = na
            v, (base, slope, q) = fast(bl, x[0], cs[j], steps, rand)
            intercept = base + np.sum(q * self.offset[j])
            deriv = self.proj(self.maps[j].T @ q.ravel()) * self.coef
            engine.lib.products(
                len(bl.pg), *bl.prod_args, *fargs(bl.prev, bl.prev, bl.pg)
            )
            for aux in bl.aux:
                aux.gradient(bl.pg)
            sg = bl.aux[1].target
            cut = np.r_[
                intercept,
                slope,
                deriv,
                self.qproj(bl.aux[0].target) * self.qscale,
                self.nproj(sg) * self.statScale,
                self.nfactor @ sg,
            ]
            assert abs(cut[0] + cut[1:] @ x - v) < 2.0e-6
            return v, cut

        v, r = zip(*self.pool.map(one, self.bl))
        return np.array(v), np.stack(r)


def station(stem, snap, seed, ref_g, ref_h, scale=1.0):
    d = jsonload(snap)
    m = make(
        stem,
        d["parents"][0],
        d["products"],
        d["order"],
        d["center"],
        seed=seed,
        h=d["h"],
        vertical=d.get("search") == "vertical",
        qscale=d["qscale"],
    )
    assert m.base == d["base"]
    m.__class__ = Stationary
    attach(m, ref_g, ref_h, scale)
    x = np.zeros(m.num + 1)
    x[: len(d["vector"])] = d["vector"]
    return m, x


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stem", type=Path)
    ap.add_argument("snap", type=Path)
    ap.add_argument("dest", type=Path)
    ap.add_argument("g", type=float)
    ap.add_argument("h", type=float)
    ap.add_argument("--seed", type=Path)
    ap.add_argument("--iters", type=int, default=350)
    ap.add_argument("--steps", type=int, default=44)
    ap.add_argument("--limit", type=int, default=140)
    ap.add_argument("--nu", type=float, default=40.0)
    ap.add_argument("--scale", type=float, default=1.0)
    a = ap.parse_args()
    m, x = station(a.stem, a.snap, a.seed, a.g, a.h, a.scale)
    y = fit(m, x, a.iters, a.dest, a.nu, 1.0, a.limit, a.steps)
    print("stationary coefficient", y[-1])
