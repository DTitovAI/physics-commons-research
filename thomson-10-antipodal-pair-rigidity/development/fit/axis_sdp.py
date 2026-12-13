from pathlib import Path
import argparse
import json
import numpy as np
import cvxpy as cp
from numpy.polynomial.chebyshev import chebvander
from scipy.optimize import minimize


def base_grid(m, n, nu):
    x = np.linspace(-m, m, n)
    a, b = np.triu_indices(len(x))
    z, w = x[a], x[b]
    r = np.sqrt((1 - z * z) * (1 - w * w))
    top = np.minimum(1, (m - z * w) / r)
    valid = top >= -1
    z, w, top = z[valid], w[valid], top[valid]
    out = [np.column_stack((z, w, -1 + t * (top + 1))) for t in np.linspace(0, 1, nu)]
    h = 0.42268742404398
    out += [np.array([[h, h, -1], [h, h, 0], [-h, h, 2**-0.5], [-h, h, -(2**-0.5)]])]
    return np.vstack(out)


def blocks(D, K):
    return [(k, q, list(range(q, D + 1, 2))) for k in range(K + 1) for q in range(2)]


def feat(y, m, bs):
    z, w, c = y.T
    maxd = max(max(ids) for k, q, ids in bs)
    maxk = max(k for k, q, ids in bs)
    a, b, t = chebvander(z / m, maxd), chebvander(w / m, maxd), chebvander(c, maxk)
    cols = []
    for k, q, ids in bs:
        for ix, i in enumerate(ids):
            for j in ids[ix:]:
                d = 1 if i == j else 2
                cols.append(
                    t[:, k]
                    * (
                        a[:, i] * b[:, j]
                        if i == j
                        else a[:, i] * b[:, j] + b[:, i] * a[:, j]
                    )
                    + (a[:, i] * a[:, j] + b[:, i] * b[:, j]) * (d / 14)
                )
    dot = z * w + np.sqrt((1 - z * z) * (1 - w * w)) * c
    pole = lambda z: (2 + 2 * z) ** -0.5 + (2 - 2 * z) ** -0.5
    rhs = (2 * np.maximum(1 - dot, 1e-8)) ** -0.5 + (pole(z) + pole(w)) / 7
    return np.column_stack(cols), rhs


def solve(grid, m, bs, trace):
    a, y = feat(grid, m, bs)
    var = []
    const = []
    blocks = []
    for _, _, ids in bs:
        s = len(ids)
        a0 = cp.Variable((s, s), symmetric=True)
        const.extend((a0 >> 0, cp.trace(a0) <= trace))
        var.extend(a0[i, j] for i in range(s) for j in range(i, s))
        blocks.append(a0)
    g = cp.Variable()
    cons = const + [g + a @ cp.hstack(var) <= y]
    p = cp.Problem(cp.Maximize(g), cons)
    p.solve(solver="CLARABEL")
    if g.value is None:
        raise RuntimeError(p.status)
    return g.value, np.array([i.value for i in var]), [a.value for a in blocks]


def run(m, D, K, trace, tag):
    bs = blocks(D, K)
    dense = base_grid(m, 57, 81)
    ad, y = feat(dense, m, bs)
    grid = base_grid(m, 10, 17)
    g0 = 0
    for i in range(24):
        g, v, grams = solve(grid, m, bs, trace)
        s = y - ad @ v
        pts = []
        ix = np.argsort(s)
        worst = s[ix[0]]
        for ind in ix:
            if s[ind] > g - 6e-9 or len(pts) >= 32:
                break
            pt = dense[ind]
            if all(np.linalg.norm(pt - p) > 0.048 for p in pts):
                pts.append(pt)
        if not pts:
            break
        grid = np.vstack([grid, pts])
        g0 = g
        if i % 5 == 0:
            print(i, "E", 0.5 + 28 * g, "grid min", 0.5 + 28 * worst, flush=True)
    print(
        "done",
        tag,
        D,
        K,
        "g-energy",
        0.5 + 28 * g,
        "sampled",
        0.5 + 28 * worst,
        len(grid),
        flush=True,
    )
    path = Path(__file__).resolve().parent
    (path / f"axis-{tag}.json").write_text(
        json.dumps(
            dict(
                m=m,
                D=D,
                K=K,
                trace=trace,
                grams=[s.tolist() for s in grams],
                g=float(g),
                sampled_worst=float(worst),
            )
        )
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("D", type=int)
    ap.add_argument("K", type=int)
    ap.add_argument("m", type=float)
    ap.add_argument("budget", type=float)
    ap.add_argument("tag")
    s = ap.parse_args()
    run(s.m, s.D, s.K, s.budget, s.tag)
