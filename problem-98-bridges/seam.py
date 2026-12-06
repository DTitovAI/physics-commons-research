"""Test seam corrections against both complementary singlet projections of the 23-spin patch."""

from pathlib import Path
import sys

sys.path.insert(
    0, str(Path(__file__).resolve().parent.parent / "problem-98-correlations")
)
from barrier import *
from projection import LocalPencil
from moments import fast_signatures
from scipy import sparse
from time import perf_counter
from hashlib import sha256
from itertools import combinations
import pickle

LOW = [1, 2, 3, 6, 8, 9, 10]
HIGH = [0, 4, 5, 7]
FACES = [
    ((2, 10), (0, 7)),
    ((2, 6, 10), (0, 4, 7)),
    ((2, 3, 10), (0, 5, 7)),
    ((2, 6, 9, 10), (0, 4, 5, 7)),
]


def compressed(keep, cache=None, paths=None):
    if paths is None:
        paths = [
            PREV / "unrestricted.json",
            PREV / "target-energy.json",
            PRE / "bulk.json",
            HERE / "bulk" / "bulk.json",
            HERE / "energy" / "bulk.json",
            HERE / "nine" / "bulk.json",
        ]
    if cache and cache.is_file():
        with cache.open("rb") as f:
            return pickle.load(f)
    mats = []
    for p in paths:
        spec = load_json(p)
        patch = Patch(spec)
        if mats:
            assert (patch.pairs, patch.single) == geometry
        else:
            geometry = (patch.pairs, patch.single)
        rec = target_parent(p, spec)
        pair = []
        for sym in patch.orientations:
            st, mat, den, w = projected_matrix(spec, rec, TARGET, patch, sym, keep)
            if not pair and not mats:
                states, weights = st, w
            assert np.array_equal(states, st) and np.array_equal(w, weights)
            pair.append((mat, den))
        mats.append(pair)
        print("projected", p.parent.name, p.name, len(states), flush=True)
    for a, b in FACES:
        raw = {"groups": patch.pairs + patch.single, "bonds": []}
        s1, s2 = fast_signatures(raw, [(0, sum(1 << k for k in t)) for t in (a, b)])
        assert s1 == s2 and set(a) <= set(LOW) and set(b) <= set(HIGH)

    def occ(s):
        return (
            np.logical_and.reduce([(states >> (2 * keep.index(i)) & 3) != 0 for i in s])
            if set(s) <= set(keep)
            else np.zeros(len(states), bool)
        )

    out = (mats, weights, np.array([occ(a) * 1.0 - occ(b) for a, b in FACES]), states)
    if cache:
        with cache.open("wb") as f:
            pickle.dump(out, f, protocol=5)
    return out


def normalized(mats, weights):
    D = sparse.diags(weights ** (-0.5))
    return [D @ sum(M.astype(float) / (2 * d) for M, d in pair) @ D for pair in mats]


def solve(groups, n=1, limit=120):
    rng = np.random.default_rng(2157)
    systems = [(normalized(g[0], g[1]), g[2][:n]) for g in groups]
    m = len(systems[0][0])
    x = np.zeros(m + n)
    x[3] = 1.0
    rows = []
    best = -100.0
    for it in range(limit):
        vals = []
        for cells, bridge in systems:
            op = sum(a * b for a, b in zip(x, cells)) + sparse.diags(x[m:] @ bridge)
            w, v = eigsh(
                op, k=1, which="SA", tol=2e-6, ncv=20, v0=rng.normal(size=op.shape[0])
            )
            u = v[:, 0]
            vals.append(w[0])
            rows.append([u @ (c @ u) for c in cells] + list(bridge @ (u * u)))
        if min(vals) > best:
            best = min(vals)
            bestx = x.copy()
        a = np.array(rows)
        opt = linprog(
            [-1] + [0] * (m - 1 + n),
            A_ub=np.c_[np.ones(len(a)), a[:, 0, None] - a[:, 1:m], -a[:, m:]],
            b_ub=a[:, 0],
            bounds=[(None, None)] + [(-16.0, 16.0)] * (m - 1) + [(-0.25, 0.25)] * n,
            method="highs",
            options={
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        assert opt.success
        x = np.r_[1 - sum(opt.x[1:m]), opt.x[1:]]
        if it % 10 == 0:
            print(it, np.round(vals, 7), best, -opt.fun, x[m:], flush=True)
        if opt.fun > 0 or best > 0.00002 or -opt.fun - best < 1e-7:
            break
    return bestx, best, -opt.fun


if __name__ == "__main__":
    root = Path(sys.argv[1])
    groups = [
        compressed(t, root / (s + ".pkl")) for t, s in [(LOW, "lower"), (HIGH, "upper")]
    ]
    for nb in [1, 4]:
        x, slack, ub = solve(groups, nb)
        print("result", nb, x, slack, ub, flush=True)
        jwrite(root / f"bridge{nb}.json", dict(x=x.tolist(), margin=slack, upper=ub))
