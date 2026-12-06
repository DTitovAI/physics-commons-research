"""Exact rational obstruction test on the reflected support. Only integer vectors enter the witness."""

from seam import *
from flint import fmpq_mat, fmpq
from barrier import row as integer_row
from scipy.sparse.linalg import eigsh


def observables(groupid, system, v, n):
    mats, w, marks, _ = system
    norm = sum(int(a) ** 2 * int(b) for a, b in zip(v, w))
    heights = integer_row(mats, w, v)
    for mark in marks[:n]:
        heights.append(
            F(sum(int(a) ** 2 * int(b) * int(y) for a, b, y in zip(v, w, mark)), norm)
        )
    return heights


def solve_rows(A, ids, count=6):
    M = [[F(1) for i in ids]] + [
        [A[i][j] - (A[i][0] if j < count else F(0)) for i in ids]
        for j in range(1, len(A[0]))
    ]
    a = fmpq_mat(
        [
            [fmpq(y.numerator, y.denominator) for y in row] + [int(k == 0)]
            for k, row in enumerate(M)
        ]
    )
    r, rank = a.rref()
    if rank != len(ids) or any(r[i, i] != 1 for i in range(rank)):
        return
    w = [F(str(r[i, rank])) for i in range(rank)]
    scores = [sum(A[i][j] * v for i, v in zip(ids, w)) for j in range(len(A[0]))]
    if (
        min(w) >= 0
        and sum(w) == 1
        and scores[0] < 0
        and len(set(scores[:count])) == 1
        and not any(scores[count:])
    ):
        return list(map(str, w)), str(scores[0])


def discover_proof(stem, mode, n, output):
    rng = np.random.default_rng(76341)
    gs = [
        compressed(q, stem / (s + ".pkl")) for q, s in [(LOW, "lower"), (HIGH, "upper")]
    ]
    if mode == "avoid":
        gs = gs[:1]
    sets = []
    for m, w, h, states in gs:
        keep = np.flatnonzero(h[0] == 0) if mode == "avoid" else np.arange(len(w))
        norm = normalized(m, w)
        sets.append(([z[keep, :][:, keep].tocsr() for z in norm], h[:n, keep], keep))
    x = np.zeros(6 + n)
    x[3] = 1
    A = []
    vectors = []
    best = -100.0
    for it in range(120):
        vals = []
        for gi, (cells, marks, kept) in enumerate(sets):
            H = sum(y * z for y, z in zip(x, cells)) + sparse.diags(x[6:] @ marks)
            ev, vs = eigsh(H, which="SA", k=1, tol=2e-7, v0=rng.normal(size=len(kept)))
            vals.append(ev[0])
            z = vs[:, 0] / np.sqrt(gs[gi][1][kept])
            v = np.zeros(len(gs[gi][1]), dtype=np.int64)
            v[kept] = np.rint(z * 4096 / abs(z).max()).astype(np.int64)
            A.append(observables(gi, gs[gi], v, n))
            vectors.append((gi, v.tolist()))
        a = np.array(A, dtype=float)
        best = max(best, min(vals))
        sol = linprog(
            [-1.0] + [0.0] * (5 + n),
            A_ub=np.c_[np.ones(len(A)), a[:, 0, None] - a[:, 1:6], -a[:, 6:]],
            b_ub=a[:, 0],
            bounds=[(None, None)] + [(-500, 500)] * (5 + n),
            method="highs",
            options={
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        assert sol.success
        x = np.r_[1.0 - sum(sol.x[1:6]), sol.x[1:]]
        if it % 8 == 0:
            print(mode, it, best, -sol.fun, flush=True)
        if sol.fun > 0:
            active = np.flatnonzero(-sol.ineqlin.marginals > 1e-12)
            r = solve_rows(A, active)
            if r:
                jwrite(
                    output,
                    dict(
                        mode=mode,
                        features=n,
                        witness=[vectors[i] for i in active],
                        probabilities=r[0],
                        energy=r[1],
                    ),
                )
                print(
                    "exact obstruction",
                    mode,
                    n,
                    len(active),
                    float(F(r[1])),
                    flush=True,
                )
                return
        if best > 0.00001 or -sol.fun - best < 1.0e-8:
            break
    print("inconclusive", mode, n, best, -sol.fun, x, flush=True)


if __name__ == "__main__":
    t = Path(sys.argv[1])
    discover_proof(t, "avoid", 0, t / "avoid.gz")
    discover_proof(t, "balance", 4, t / "balance.gz")
