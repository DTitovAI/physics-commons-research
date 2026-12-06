"""Rayleigh oracle for small trust regions and larger consistency relaxations."""

from pencil import *
from scipy.sparse.linalg import LinearOperator
import ctypes as ct
from concurrent.futures import ThreadPoolExecutor
from time import perf_counter as now


def fargs(*v):
    return [ct.c_void_p(a.ctypes.data) for a in v]


def init(folder):
    global lib
    lib = ct.CDLL(str(folder / "contract.so"))
    for f in ("grad", "fill", "step", "products"):
        func = getattr(lib, f)
        func.restype = None
        func.argtypes = [ct.c_int] + [ct.c_void_p] * 5


class Block:
    def __init__(self, z, seed):
        self.__dict__.update(z)
        self.rng = np.random.default_rng(seed)
        self.n = len(self.di)
        self.tag = f"{self.mask}{'+' if self.parity == 1 else '-'}"
        self.terms = fargs(self.src, self.dst, self.v)
        self.prod_args = fargs(self.row, self.col)
        self.prev = self.rng.standard_normal(self.n) / np.sqrt(self.n)
        self.data = self.base.copy()
        self.aux = []

    def matrix(self, dg, c):
        self.data[:] = self.base + dg * self.slope
        self.data[self.di] += c[0, self.pat] * self.scale
        lib.fill(len(self.v), *self.terms, *fargs(c, self.data))
        for aux in self.aux:
            aux.fill(self.data)
        return sparse.csr_matrix(
            (self.data, self.col, self.ptr), shape=(self.n, self.n)
        )

    def gradient(self, u, v, shape):
        q = np.empty(len(self.data), float)
        u, v = map(np.ascontiguousarray, (u, v))
        lib.products(len(q), *self.prod_args, *fargs(u, v, q))
        z = np.zeros(shape)
        z[0] = np.bincount(
            self.pat, weights=q[self.di] * self.scale, minlength=shape[1]
        )
        lib.grad(len(self.v), *self.terms, *fargs(q, z))
        return float(self.base @ q), float(self.slope @ q), sc.sub_sums(z, "up")

    def ray(self, dg, c, tol=1e-6, k=1, reset=0.06):
        t = now()
        m = self.matrix(dg, c)
        v0 = self.prev + reset * self.rng.standard_normal(self.n) / np.sqrt(self.n)
        tb = now()
        w, V = eigsh(m, k=k, which="SA", tol=tol, ncv=28, v0=v0, maxiter=4000)
        self.prev = V[:, 0].copy()
        self.ritz = V
        self.eigs = w
        ts = now()
        gr = self.gradient(self.prev, self.prev, c.shape)
        te = now()
        self.stamp = np.array([tb - t, ts - tb, te - ts])
        return w[0], gr


class Model:
    def __init__(self, folder, raw, select=None):
        self.folder = folder
        init(folder.parent)
        self.raw = raw
        self.base = raw["base"]
        self.f = sum(len(a) == 2 for a in raw["groups"])
        self.shape = (1 + len(raw["bonds"]), 1 << self.f)
        self.i, self.a, self.j, self.b = np.array(raw["terms"], dtype=int).T
        self.bl = []
        for p in sorted(folder.glob("[0-9]*.pkl")):
            if select and int(p.stem) not in select:
                continue
            with p.open("rb") as fp:
                pair = pickle.load(fp)
            for b in pair:
                self.bl.append(Block(b, 327 + len(self.bl)))
        assert self.bl

    def coefs(self, w):
        x = np.zeros(self.shape)
        np.add.at(x, (self.i, self.a), w)
        np.add.at(x, (self.j, self.b), -w)
        return sc.sub_sums(x, "down")

    def cut(self, r):
        b, s, gr = r
        return np.r_[b, s, gr[self.i, self.a] - gr[self.j, self.b]]

    def rays(self, x, tol=2e-6, k=1, reset=0.05, chosen=None):
        c = self.coefs(x[1:])
        blocks = self.bl if chosen is None else chosen

        def call(bl):
            v, gr = bl.ray(x[0], c, tol, k, reset)
            cut = self.cut(gr)
            assert abs(v - cut[0] - cut[1:] @ x) < 1e-6, (v, cut[0] + cut[1:] @ x)
            return v, cut

        ev, cuts = zip(*[call(bl) for bl in blocks])
        return np.array(ev), np.stack(cuts)


def test():
    stem = Path(sys.argv[1])
    raw = jsonload(PRE / "bulk-search.json.gz")
    t = now()
    m = Model(stem / "cache", raw)
    print("loaded", now() - t, len(m.bl), flush=True)
    x = np.array(raw["vector"])
    for dg in [0, 0.63 - (x[0] + m.base)]:
        w = x.copy()
        w[0] += dg
        t = now()
        ev, rays = m.rays(w, 1e-6, 1)
        for bl, e, r in zip(m.bl, ev, rays):
            print(
                bl.tag,
                bl.n,
                round(e, 7),
                round(r[1], 4),
                round(np.linalg.norm(r[2:]), 4),
                np.round(bl.stamp, 3),
                flush=True,
            )
        print("elapsed", now() - t, "min", ev.min(), flush=True)


if __name__ == "__main__":
    test()
