"""Integer matrices for the spin-dependent links between the exclusive end dimers."""

from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "problem-98-correlations"))
from enhanced_seam import *
from quadratic import hop_poly, jordan
from pencil import dot, add, onsite, group, transform
from projection import project
from fusion import IDENTITY
from barrier import exact_expectation
from separate import solve_rows
from fractions import Fraction as F


def pairs(pairs, i, j):
    p = dot(pairs[i], pairs[j])
    u = dot(pairs[i], (pairs[j][0],))
    v = dot(pairs[j], (pairs[i][0],))
    for w, h in p.items():
        add(u, w, -h / 2)
        add(v, w, -h / 2)
    return [p, jordan(p, p), hop_poly(pairs, i, j), u, v]


def atoms(keep, systems):
    p = Patch(load_json(HERE / "bulk" / "bulk.json"))
    groups = [p.pairs[i] for i in keep] + p.single
    sign = 1 if keep == LOW else -1
    i, j = (2, 10) if keep == LOW else (0, 7)
    w, h, states = systems[1:]
    out = []
    for k, pol in enumerate(pairs(p.pairs, i, j)):
        rev = project(pol, MIRROR, {})
        if k == 4:
            assert rev == {z: -v for z, v in pairs(p.pairs, i, j)[3].items()}
            continue
        poly = {}
        for part in [pol, rev]:
            for word, value in part.items():
                add(poly, word, sign * value / 2)
        base = LocalPencil(poly, {}, declared_groups=groups)
        base.active = list(range(base.f))
        base.passive = []
        st, (a, _) = base.matrices(0)
        assert np.array_equal(st, states)
        assert not (a - a.T).nnz
        out.append((a, base.den[0]))
    return out


def obtain(root, cache=True):
    gs = [
        complete(k, root / (s + ".pkl") if cache else None)
        for k, s in [(LOW, "lower"), (HIGH, "upper")]
    ]
    return [(g, atoms(k, g)) for k, g in zip((LOW, HIGH), gs)]


def row_spin(gi, g, ats, v):
    _, w, _, _ = g
    row = sep.observables(gi, g, v, 6)
    norm = sum(int(x) ** 2 * int(y) for x, y in zip(v, w))
    return row + [
        (F(exact_expectation(m, v), d * norm) if m.nnz else F(0)) for m, d in ats
    ]


def solve(gs, output, n=4, warm=None):
    rng = np.random.default_rng(771)
    systems = []
    for (mats, w, h, states), ats in gs:
        norm = sparse.diags(w ** (-0.5))
        systems.append(
            normalized(mats, w)
            + [sparse.diags(v) for v in h]
            + [norm @ a @ norm / den for a, den in ats[:n]]
        )
    k = len(gs[0][0][0])
    m = k + 6 + n
    x = np.zeros(m)
    x[3] = 1
    A = []
    vectors = []
    best = -100.0
    if warm:
        from pencil import jsonload

        for gi, v in jsonload(warm)["witness"]:
            A.append(row_spin(gi, *gs[gi], np.asarray(v, dtype=np.int64))[:m])
            vectors.append((gi, v))
    for it in range(520):
        values = []
        for gi, cells in enumerate(systems):
            op = sum(z * d for z, d in zip(cells, x))
            val, w = eigsh(
                op, k=1, which="SA", tol=1e-7, ncv=26, v0=rng.normal(size=op.shape[0])
            )
            values.append(val[0])
            u = w[:, 0] / np.sqrt(gs[gi][0][1])
            v = np.rint(4096 * u / abs(u).max()).astype(np.int64)
            A.append(row_spin(gi, *gs[gi], v)[:m])
            vectors.append((gi, v.tolist()))
        best = max(best, min(values))
        a = np.array(A, dtype=float)
        sol = linprog(
            [-1.0] + [0.0] * (m - 1),
            A_ub=np.c_[np.ones(len(A)), a[:, 0, None] - a[:, 1:k], -a[:, k:]],
            b_ub=a[:, 0],
            bounds=[(None, None)] + [(-40, 40)] * (k - 1) + [(-1, 1)] * (m - k),
            method="highs",
            options={
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        assert sol.success
        x = np.r_[1.0 - sum(sol.x[1:k]), sol.x[1:]]
        if not it % 8:
            print("spin", it, best, -sol.fun, flush=True)
        if sol.fun > 0:
            ids = np.flatnonzero(-sol.ineqlin.marginals > 1e-10)
            soln = solve_rows(A, ids, k)
            if soln:
                mass, ee = soln
                print("rational", len(ids), float(F(ee)))
                jwrite(
                    output,
                    dict(
                        mode="balance",
                        features=6,
                        nspin=n,
                        templates=k,
                        witness=[vectors[i] for i in ids],
                        probabilities=mass,
                        energy=ee,
                    ),
                )
                return
        if best > 5.0e-6 or -sol.fun - best < 1.0e-8:
            break
    print("no rational obstruction yet", best, -sol.fun, x)


if __name__ == "__main__":
    t = Path(sys.argv[1])
    gs = obtain(t)
    solve(gs, t / "spin.gz")
