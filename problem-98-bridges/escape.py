"""Try to pass the previous two obstructions using the two additional physical parents."""

from mixed_test import *
from barrier import row as exact_row
from separate import solve_rows
from scipy.linalg import eigh


def trial(gs, out, marks=0, limit=110):
    rng = np.random.default_rng(45)
    mats = []
    for g, _ in gs:
        a, w, h, states = g
        mats.append(normalized(a, w) + [sparse.diags(p) for p in h[:marks]])
    n = 8 + marks
    x = np.zeros(n)
    x[6] = 1
    rows = []
    best = -100.0
    for i in range(limit):
        vals = []
        for gi, ops in enumerate(mats):
            A = sum(t * a for t, a in zip(x, ops, strict=True))
            if A.shape[0] < 300:
                e, v = eigh(A.toarray(), subset_by_index=(0, 0))
            else:
                e, v = eigsh(
                    A,
                    k=1,
                    which="SA",
                    tol=1.0e-7,
                    ncv=32,
                    v0=rng.normal(size=A.shape[0]),
                )
            vals.append(e[0])
            y = v[:, 0]
            rows.append([float(y @ (m @ y)) for m in ops])
        val = min(vals)
        if val > best:
            best = val
            coeff = np.rint(100000 * x).astype(int)
            coeff[0] = 100000 - sum(coeff[1:8])
            jwrite(
                out, dict(trial=vals, step=i, coeff=coeff.tolist(), denominator=100000)
            )
        a = np.asarray(rows)
        r = linprog(
            [-1.0] + [0.0] * (n - 1),
            A_ub=np.c_[np.ones(len(a)), a[:, 0, None] - a[:, 1:8], -a[:, 8:]],
            b_ub=a[:, 0],
            bounds=[(None, None)] + [(-6, 6)] * 7 + [(-0.25, 0.25)] * marks,
            method="highs",
        )
        assert r.success
        x = np.r_[1 - sum(r.x[1:8]), r.x[1:]]
        if i % 5 == 0:
            print("test", marks, i, best, -r.fun, flush=True)
        if best > 0.00035 or -r.fun - best < 2.0e-6 or r.fun > 0:
            break
    print("end", marks, best, -r.fun, flush=True)


if __name__ == "__main__":
    t = Path(sys.argv[1])
    gs = extended(t)
    for z in (0, 6):
        trial(gs, t / f"pass{z}.json", z)
