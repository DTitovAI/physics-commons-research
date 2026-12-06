"""Test both layers with the central and outer vertical faces left intact."""

from arm import *
from spin_seam import row_spin
from separate import solve_rows
from scipy.linalg import eigh


def prepare(root=None):
    gs = extended(root)
    x = projected(SECOND, root / "second.pkl" if root else None)
    z = sparse.csr_matrix((len(x[1]), len(x[1])), dtype=np.int64)
    return gs + [(x, [(z, 1)] * 51)]


def find(gs, out, n=51, limit=500, warm=(), shift=0.0):
    rng = np.random.default_rng(9648)
    rows = []
    cols = []
    systems = []
    for (mat, w, h, st), ats in gs:
        W = sparse.diags(w ** (-0.5))
        systems.append(
            normalized(mat, w)
            + [sparse.diags(v) for v in h]
            + [W @ a @ W / d for a, d in ats[:n]]
        )
    k = 8
    m = k + 6 + n

    def record(tag, v):
        y = v * np.sqrt(gs[tag][0][1])
        y /= np.linalg.norm(y)
        rows.append([float(y @ (c @ y)) for c in systems[tag]])
        cols.append((tag, v))

    def inspect(tag, x, cnt):
        dim = systems[tag][0].shape[0]
        a = sum(c * z for c, z in zip(x, systems[tag][: len(x)], strict=True) if c)
        if dim < 300:
            z, V = eigh(a.toarray(), subset_by_index=[0, cnt - 1])
        else:
            z, V = eigsh(
                a - shift * sparse.eye(dim),
                k=cnt,
                which="SA",
                v0=rng.normal(size=dim),
                tol=3e-6,
                ncv=35,
            )
            z += shift
        for v in V.T:
            y = v / np.sqrt(gs[tag][0][1])
            record(tag, np.rint(4096 * y / max(abs(y))).astype(np.int64))
        return float(z[0])

    for name in ("trimer.json.gz", "fourth-signed.json.gz", *warm):
        for j, v in jsonload(ROOT / name)["witness"]:
            record(j, np.array(v, dtype=np.int64))
    for v in [
        np.array(load_json(ROOT / "combination.json")["coeff"]) / 100000.0,
        np.eye(8)[7],
        np.eye(8)[6],
    ]:
        print("seed", inspect(2, v, 2), flush=True)
    best = -10.0
    for it in range(limit):
        a = np.array(rows)
        sol = linprog(
            [-1.0] + [0.0] * (m - 1),
            A_ub=np.c_[np.ones(len(a)), a[:, 0, None] - a[:, 1:k], -a[:, k:]],
            b_ub=a[:, 0],
            bounds=[(None, None)] + [(-25, 25)] * 7 + [(-1, 1)] * (m - k),
            method="highs",
            options={
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        assert sol.success
        x = np.r_[1 - sum(sol.x[1:k]), sol.x[1:]]
        if sol.fun > 0:
            ids = np.flatnonzero(-sol.ineqlin.marginals > 1e-10)
            obs = [row_spin(j, *gs[j], v)[:m] for j, v in (cols[i] for i in ids)]
            mass = solve_rows(obs, list(range(len(ids))), 8)
            if mass:
                jwrite(
                    out,
                    dict(
                        mode="balance",
                        features=6,
                        nspin=n,
                        templates=8,
                        support=SECOND,
                        witness=[(cols[i][0], cols[i][1].tolist()) for i in ids],
                        probabilities=mass[0],
                        energy=mass[1],
                    ),
                )
                print(
                    "rational obstruction", n, len(ids), float(F(mass[1])), flush=True
                )
                return
        e = [inspect(q, x, 2) for q in (0, 1)]
        if it % 30 == 0 or min(e) > 0:
            e.append(inspect(2, x[:k], 2))
            best = max(best, min(e))
        if not it % 10:
            print(it, min(e), -sol.fun, best, flush=True)
        if best > 1.0e-6:
            break
    print("no proof", n, best, -sol.fun, flush=True)


if __name__ == "__main__":
    t = Path(sys.argv[1])
    find(prepare(t), t / "wider.gz")
