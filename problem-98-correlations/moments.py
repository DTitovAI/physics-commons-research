"""A joint variational pencil with consistent reduced observables on several fragments.

Within an orbit subtract the arithmetic mean, even when the two supports have
different shapes. Centering the binary projectors is for conditioning only.
"""

from joints import *
from collections import Counter


def optional_raw(p):
    if p.name == "cache":
        return jsonload(PRE / "bulk-search.json.gz")
    return jsonload(p / "seed.gz")


def probes(raw, order=2, include=True):
    pairs = [tuple(map(tuple, g)) for g in raw["groups"] if len(g) == 2]
    bonds = [tuple(tuple(map(tuple, g)) for g in b) for b in raw["bonds"]]
    f = len(pairs)
    for mask in range(1, 1 << f):
        if mask.bit_count() <= min(f, order + 2):
            yield 0, mask
    for e, bond in enumerate(bonds, 1):
        free = [
            i for i, p in enumerate(pairs) if not set(p).intersection(bond[0] + bond[1])
        ]
        both = len(bond[0]) == len(bond[1]) == 1
        for r in range(int(both), order + 1):
            for comb in combinations(free, r):
                yield e, sum(1 << i for i in comb)


def fast_signatures(raw, pairs):
    """Use 16-spaced coordinates to batch exact group actions, then form integer keys."""
    bonds = [tuple(tuple(map(tuple, g)) for g in b) for b in raw["bonds"]]
    groups = [tuple(map(tuple, g)) for g in raw["groups"]]
    # Each component is even-normalized by the componentwise minimum of the entire support.
    with_sym = []
    for sym in group():

        def code(p):
            x, y, z = transform(p, sym)
            return (x + 32) * 65536 + (y + 32) * 256 + z + 32

        def block(b):
            return tuple(sorted(code(p) for p in b))

        bp = [block(g) for g in groups]
        be = [()] + [tuple(sorted(block(b) for b in edge)) for edge in bonds]
        marks = [()]
        for s in bp[: sum(len(g) == 2 for g in groups)]:
            marks += [tuple(sorted(old + (s,))) for old in marks]
        with_sym.append((be, marks))
    for e, mask in pairs:
        best = None
        for be, marks in with_sym:
            # Offset from lexicographically first site. 0xfefefe clears all parity bits.
            ends = be[e]
            sel = marks[mask]
            o = (
                min(ends[0][0] if ends else 1 << 30, sel[0][0] if sel else 1 << 30)
                & 0xFEFEFE
            )
            flat = (
                tuple((len(g), g[0] - o, g[-1] - o) for g in ends),
                tuple((g[0] - o, g[-1] - o) for g in sel),
            )
            if best is None or flat < best:
                best = flat
        yield best


def registry(paths, raws, order):
    oc = defaultdict(list)
    for j, (p, raw) in enumerate(zip(paths, raws)):
        cache = p / f"orbits{order}.pkl"
        if cache.exists():
            with cache.open("rb") as fp:
                allprobes = pickle.load(fp)
        else:
            pairs = list(probes(raw, order))
            allprobes = list(zip(fast_signatures(raw, pairs), pairs))
            with cache.with_suffix(".working").open("wb") as fp:
                pickle.dump(allprobes, fp)
            cache.with_suffix(".working").replace(cache)
        for key, (e, m) in allprobes:
            oc[key].append((j, e, m))
    return [a for a in oc.values() if len(a) >= 2]


def linear_map(paths, raws, order, centering, style="full"):
    orbits = registry(paths, raws, order)
    if style == "cross":
        orbits = [o for o in orbits if len(set(row[0] for row in o)) > 1]
    if style == "flat":
        orbits = [
            o for o in orbits if (len(set(row[0] for row in o)) > 1 or len(o) < 12)
        ]
    n = sum(map(len, orbits))
    sparse_parts = [([], [], []) for _ in paths]
    tags = []
    coef = []
    atoms = []
    for tag, orbit in enumerate(orbits):
        for j, e, m in orbit:
            raw = raws[j]
            f = sum(len(g) == 2 for g in raw["groups"])
            rr, cc, vv = sparse_parts[j]
            bond = raw["bonds"][e - 1] if e else ()
            size = m.bit_count()
            both = bool(e and all(len(g) == 1 for g in bond))
            # For two single ends require a marked triplet in every summand.
            base_scale = (1.0 if e else 0.50) * (
                0.82 if e and all(len(g) == 2 for g in bond) else 1.0
            )
            factor = base_scale * (1.55**size if centering else 1.0)
            s = m
            while True:
                k = s.bit_count()
                alpha = (-centering) ** (size - k)
                if both:
                    alpha *= k / size
                if alpha and (s or e):
                    rr.append(e * (1 << f) + s)
                    cc.append(len(tags))
                    vv.append(alpha)
                if s == 0:
                    break
                s = (s - 1) & m
            tags.append(tag)
            coef.append(factor)
            atoms.append((j, e, m))
    ops = []
    for (rr, cc, vv), raw in zip(sparse_parts, raws):
        f = sum(len(g) == 2 for g in raw["groups"])
        ops.append(
            sparse.csc_matrix(
                (vv, (rr, cc)), shape=((1 + len(raw["bonds"])) * (1 << f), n)
            )
        )
    print(
        "moment orbits",
        len(orbits),
        "directions",
        n - len(orbits),
        "cross",
        sum(len(set(r[0] for r in o)) > 1 for o in orbits),
        flush=True,
    )
    return ops, np.array(tags), np.array(coef), atoms


def vterm(model, h):
    off = np.zeros(model.shape)
    if not h:
        return off
    loc = []
    for k, b in enumerate(model.raw["bonds"], 1):
        if min(map(len, b)) != 2:
            continue
        (x, y, z), (u, v, w) = [tuple(map(min, zip(*a))) for a in b]
        if x == u and y == v and abs(z - w) == 1:
            loc.append(k)
    assert loc
    off[loc, 0] = h / len(loc)
    return off


def coeffseed(model, x):
    cc = np.zeros(model.shape)
    np.add.at(cc, (model.i, model.a), x[1:])
    np.add.at(cc, (model.j, model.b), -x[1:])
    return cc


class Joint:
    def __init__(
        self,
        paths,
        raws,
        order=2,
        p=0.55,
        portion=0.5,
        style="full",
        h=0.09,
        planes=False,
    ):
        self.raw = {}
        self.paths = paths
        self.mods = [Model(path, raw) for path, raw in zip(paths, raws)]
        self.maps, self.tags, self.coef, self.atoms = linear_map(
            paths, raws, order, p, style
        )
        self.count = np.bincount(self.tags)
        self.num = len(self.tags)
        self.pool = ThreadPoolExecutor(4)
        self.offset = []
        self.bl = []
        self.base = 0.0
        self.frac = [1.0] if len(paths) == 1 else [portion, 1.0 - portion]
        for j, (m, r) in enumerate(zip(self.mods, self.frac)):
            path = paths[j]
            x = np.array(m.raw["vector"])
            g = m.base + x[0]
            self.base += r * g
            h0 = (
                0.0
                if (path.name in ("planar-target", "flat", "plane9"))
                else (
                    0.026
                    if path.name == "weak-layer-target"
                    else 0.033
                    if path.name == "mirror"
                    else 0.09
                )
            )
            h1 = 0 if not h0 else (h if j == len(paths) - 1 else h0 * r)
            if j and h0 and paths[0].name == "weak-layer-target":
                h1 -= 0.026 * self.frac[0]
            off = coeffseed(m, x) * r + vterm(m, h1 - r * h0)
            self.offset.append(off)
            for bl in m.bl:
                bl.base = r * (bl.base + bl.slope * x[0])
                bl.slope *= r
                bl.j = j
                self.bl.append(bl)
        self.bl.sort(key=lambda bl: -bl.n)
        self.raw = dict(
            base=self.base,
            parents=[p.name for p in paths],
            portions=self.frac,
            order=order,
            center=p,
            h=h,
        )

    def proj(self, v):
        return v - (np.bincount(self.tags, weights=v) / self.count)[self.tags]

    def weights(self, x):
        z = self.proj(self.coef * x[1:])
        return [
            off + (M @ z).reshape(off.shape) for M, off in zip(self.maps, self.offset)
        ]

    def sweep(self, x, steps, rand):
        cs = [sc.sub_sums(k, "down") for k in self.weights(x)]

        def call(bl):
            j = bl.j
            v, (base, slope, q) = fast(bl, x[0], cs[j], steps, rand)
            intercept = base + np.sum(q * self.offset[j])
            deriv = self.proj(self.maps[j].T @ q.ravel()) * self.coef
            cut = np.r_[intercept, slope, deriv]
            assert abs(cut[0] + cut[1:] @ x - v) < 1.0e-6
            return v, cut

        v, r = zip(*self.pool.map(call, self.bl))
        return np.array(v), np.stack(r)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("stem", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("names", nargs="+")
    p.add_argument("--order", type=int, default=2)
    p.add_argument("--p", type=float, default=0.55)
    p.add_argument("--nu", type=float, default=40.0)
    p.add_argument("--portion", type=float, default=0.65)
    p.add_argument("--iters", type=int, default=450)
    p.add_argument("--limit", type=int, default=130)
    p.add_argument("--steps", type=int, default=44)
    p.add_argument("--h", type=float, default=0.09)
    p.add_argument("--seed", type=Path)
    p.add_argument("--resume", type=Path)
    a = p.parse_args()
    paths = [a.stem / s for s in a.names]
    raws = [optional_raw(q) for q in paths]
    if a.seed:
        raws[-1] = jsonload(a.seed)
    m = Joint(paths, raws, a.order, a.p, a.portion, h=a.h)
    x = np.zeros(m.num + 1)
    if a.resume:
        x = np.asarray(jsonload(a.resume)["vector"])
        assert len(x) == m.num + 1
    fit(m, x, a.iters, a.out, a.nu, 1.0, a.limit, a.steps)


if __name__ == "__main__":
    main()
