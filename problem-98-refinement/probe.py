"""Search for a dual obstruction. A numerical optimum is *not* a certificate."""

from arms import *
import engine
from engine import fargs
from scipy.linalg import eigh


def data(tag, t, o):
    j, k = (tag.split("-") + [None])[:2]
    return prepare(j, int(k) if k else None, t, o)


class Probe:
    def __init__(self, tag, t, o):
        self.tag = tag
        a, w, st = data(tag, t, o)
        self.S = np.sqrt(w)
        self.m = normalized(a, w)
        self.rng = np.random.default_rng(776)
        self.rays = []
        self.small = np.empty((len(paths), 0, 0))
        self.past = []

    def minimize(self, x):
        z = sum(b * c for b, c in zip(x, self.m) if b)
        z.sort_indices()
        assert z.indices.dtype == z.indptr.dtype == np.int32

        def mv(y):
            y = np.ascontiguousarray(y)
            v = np.empty_like(y)
            engine.lib.step(len(y), *fargs(z.data, z.indices, z.indptr, y, v))
            return v - 0.08 * y

        op = LinearOperator(z.shape, matvec=mv, dtype=float)
        e, q = eigsh(
            op, which="SA", ncv=32, k=1, tol=1e-5, v0=self.rng.normal(size=len(self.S))
        )
        u = q[:, 0].copy()
        assert abs(e[0] + 0.08 - u @ (z @ u)) < 1e-7
        for _ in range(2):
            if self.rays:
                Q = np.array(self.rays)
                u -= Q.T @ (Q @ u)
        if np.linalg.norm(u) > 1e-5:
            u /= np.linalg.norm(u)
            self.rays.append(u)
            Q = np.array(self.rays)
            self.small = np.pad(self.small, ((0, 0), (0, 1), (0, 1)))
            self.small[:, :, -1] = self.small[:, -1, :] = np.asarray(
                [Q @ (A @ u) for A in self.m]
            )
        return float(e[0] + 0.08)

    def cut(self, x, rows, vec):
        e, q = eigh(np.tensordot(x, self.small, axes=1))
        uu = q[:, 0] @ np.array(self.rays)
        a = uu / self.S
        v = np.rint(a * 4096 / np.max(np.abs(a))).astype(np.int16)
        u = v * self.S
        u /= np.linalg.norm(u)
        rows.append(q[:, 0] @ self.small @ q[:, 0])
        vec.append((self.tag, v))
        return e[0]


def opt(rows):
    a = np.array(rows)
    s = linprog(
        [-1] + [0] * (len(paths) - 1),
        A_ub=np.c_[np.ones(len(a)), a[:, 0, None] - a[:, 1:]],
        b_ub=a[:, 0],
        bounds=[(None, None)] + [(-20, 20)] * (len(paths) - 1),
        method="highs",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
        },
    )
    assert s.success
    return (
        -s.fun,
        np.r_[1 - sum(s.x[1:]), s.x[1:]],
        np.flatnonzero(-s.ineqlin.marginals > 1e-11),
    )


def hunt(t, o, tags):
    engine.init(t)
    tests = [Probe(k, t, o) for k in tags]
    rows = []
    vec = []
    n = len(paths)
    x = (
        np.array(jsonload(R / "coeff.json")["numerators"]) / 10000
        if len(tags) > 4
        else np.eye(n)[-1]
    )
    for it in range(31):
        start = time.monotonic()
        ev = [p.minimize(x) for p in tests]
        print(
            "full",
            it,
            np.round(ev, 7),
            np.round(x, 4),
            round(time.monotonic() - start, 2),
            flush=True,
        )
        if min(ev) > 2e-6:
            print("feasible candidate")
            (t / "candidate.json").write_text(
                __import__("json").dumps(
                    dict(tests=tags, coef=x.tolist(), estimates=ev)
                )
            )
            return
        for step in range(50):
            cuts = [p.cut(x, rows, vec) for p in tests]
            top, x, ids = opt(rows)
            if top < -2e-9:
                print("negative", top, "rows", len(ids))
                jwrite(
                    t / "found.gz",
                    dict(rows=[(vec[k][0], vec[k][1].tolist()) for k in ids]),
                )
                return
            if top - min(cuts) < max(3e-6, top * 0.04):
                break
        print("compressed", it, step, top, min(cuts), flush=True)
    print("inconclusive", flush=True)


if __name__ == "__main__":
    hunt(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3:])
