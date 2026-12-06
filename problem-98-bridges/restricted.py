"""Cutting-plane search on complementary singlet and mixed-layer projections."""

from arm import *
from escape import eigh
from separate import solve_rows
from barrier import row as exact_row
from time import monotonic


def search(groups, out, limit=150, extra=False):
    rng = np.random.default_rng(64341)
    ops = [normalized(g[0], g[1]) for g in groups]
    m = 8
    x = np.array(load_json(out.parent / "pass0.json")["coeff"]) / 1.0e5
    assert len(x) == 8
    rows = []
    vecs = []
    best = -10
    start = monotonic()
    upper = 9.0
    for it in range(limit):
        e = []
        need = True
        for gi, ms in enumerate(ops):
            if gi >= 2 and min(e) < 0 and it % 12:
                break
            A = sum(y * T for y, T in zip(x, ms))
            if A.shape[0] < 300:
                v, Q = eigh(A.toarray(), subset_by_index=[0, 2])
            else:
                v, Q = eigsh(
                    A,
                    k=2,
                    which="SA",
                    tol=2e-6,
                    ncv=30,
                    v0=rng.normal(size=len(groups[gi][1])),
                )
            e.append(v[0])
            for col in Q.T:
                u = col / np.sqrt(groups[gi][1])
                v = np.rint(4096 * u / abs(u).max()).astype(np.int64)
                y = v * np.sqrt(groups[gi][1])
                y /= np.linalg.norm(y)
                vecs.append((gi, v))
                rows.append([float(y @ (a @ y)) for a in ms])
        if len(e) == len(ops) and min(e) > best:
            best = min(e)
            coeff = np.rint(x * 100000).astype(int)
            coeff[0] = 100000 - sum(coeff[1:])
            jwrite(
                out, dict(estimate=e, step=it, coeff=coeff.tolist(), denominator=100000)
            )
        a = np.array(rows)
        r = linprog(
            [-1.0] + [0.0] * (m - 1),
            A_ub=np.c_[np.ones(len(a)), a[:, 0, None] - a[:, 1:]],
            b_ub=a[:, 0],
            bounds=[(None, None)] + [(-15.0, 15.0)] * (m - 1),
            method="highs",
            options={
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        assert r.success
        x = np.r_[1.0 - sum(r.x[1:]), r.x[1:]]
        upper = -r.fun
        if it % 5 == 0 or upper < 0:
            print(
                "try",
                len(groups),
                it,
                round(monotonic() - start, 1),
                best,
                upper,
                np.round(e, 7),
                flush=True,
            )
        if upper < 0:
            ids = np.flatnonzero(-r.ineqlin.marginals > 1e-11)
            exact = [
                exact_row(groups[i][0], groups[i][1], v)
                for i, v in (vecs[j] for j in ids)
            ]
            ans = solve_rows(exact, list(range(len(ids))), 8)
            if ans:
                jwrite(
                    out.with_suffix(".gz"),
                    dict(
                        energy=ans[1],
                        probabilities=ans[0],
                        witness=[(int(vecs[i][0]), vecs[i][1].tolist()) for i in ids],
                    ),
                )
                print("exact obstruction", float(F(ans[1])), flush=True)
                return
        if best > 5.0e-5 or upper - best < 1.0e-7:
            break
    print("done", it, best, upper, flush=True)


if __name__ == "__main__":
    t = Path(sys.argv[1])
    groups = [g for g, _ in more(t)]
    if len(sys.argv) > 2:
        groups.append(projected(SECOND, t / "second.pkl"))
    search(groups, t / f"combined{len(groups)}.json")
