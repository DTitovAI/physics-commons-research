from pathlib import Path
import json, sys
import numpy as np
import cvxpy as cp
from scipy.linalg import qr
from scipy.optimize import minimize
from numpy.polynomial.chebyshev import chebvander
from axis_sdp import base_grid

h = 0.422687424043984
m = 0.59
E = 32.716949460147584
g = (E - 0.5) / 28


def blocks(D, K):
    bs = []
    for k in range(K + 1):
        for q in range(2):
            vanish = bool(k % 8 == 0 and q == 0 or k % 8 == 4 and q == 1)
            ds = list(range(q, D + 1 - 2 * vanish, 2))
            if ds:
                bs.append((k, q, vanish, ds))
    return bs


def basis(x, bs):
    d = max(max(b[3]) for b in bs)
    allp = chebvander(x / m, d)
    return [
        allp[:, ds] * (((x - h) * (x + h) / m**2)[:, None] if van else 1)
        for k, q, van, ds in bs
    ]


def feat(y, bs):
    z, w, c = y.T
    zs, ws = basis(z, bs), basis(w, bs)
    ct = chebvander(c, max(v[0] for v in bs))
    cols = []
    for (k, q, van, ids), a, b in zip(bs, zs, ws):
        for i in range(len(ids)):
            for j in range(i, len(ids)):
                d = 1 if i == j else 2
                cols.append(
                    ct[:, k]
                    * (
                        a[:, i] * b[:, j]
                        if i == j
                        else a[:, i] * b[:, j] + b[:, i] * a[:, j]
                    )
                    + (a[:, i] * a[:, j] + b[:, i] * b[:, j]) * (d / 14)
                )
    t = z * w + np.sqrt((1 - z * z) * (1 - w * w)) * c
    p = lambda z: (2 + 2 * z) ** (-0.5) + (2 - 2 * z) ** (-0.5)
    return np.column_stack(cols), (2 - 2 * t) ** (-0.5) + (p(z) + p(w)) / 7


def barrier(pts):
    z, w, c = pts.T
    return (
        (z * z - h * h) ** 2
        + (w * w - h * h) ** 2
        + (1 + c) * c * c * (c * c - 0.5) ** 2
    )


contacts = np.array([[h, h, -1.0], [h, h, 0], [h, -h, 2**-0.5], [h, -h, -(2**-0.5)]])


def equations(bs):
    a, y = feat(contacts, bs)
    A = [*a]
    b = [*(y - g)]
    for ix, x in enumerate(contacts):
        for j in [0] if ix == 0 else [0, 2]:
            pt = x.astype(complex)
            pt[j] += 1e-18j
            u, v = feat(pt[None, :], bs)
            A.append(u[0].imag / 1e-18)
            b.append(v[0].imag / 1e-18)
    A = np.array(A)
    b = np.array(b)
    _, R, rows = qr(A.T, pivoting=True)
    rank = sum(abs(np.diag(R)) > 1e-8)
    use = rows[:rank]
    return A[use], b[use]


def solve(pts, bs, eq, bud):
    a, y = feat(pts, bs)
    D = barrier(pts)
    X = []
    v = []
    cons = []
    for k, q, van, ids in bs:
        s = len(ids)
        x = cp.Variable((s, s), symmetric=True)
        cons.extend([x >> np.eye(s) * 2e-8, cp.trace(x) <= bud])
        X.append(x)
        v.extend(x[i, j] for i in range(s) for j in range(i, s))
    v = cp.hstack(v)
    eta = cp.Variable()
    cons.extend([g + a @ v + D * eta <= y + 5e-13, eq[0] @ v == eq[1], eta <= 1])
    prob = cp.Problem(cp.Maximize(eta), cons)
    prob.solve(solver="CLARABEL")
    if eta.value is None:
        raise RuntimeError(prob.status)
    return float(eta.value), v.value, [x.value for x in X]


def run(D, K, bud, tag):
    bs = blocks(D, K)
    eq = equations(bs)
    grid = base_grid(m, 10, 17)
    dense = base_grid(m, 51, 65)
    rng = np.random.default_rng(141)
    near = []
    for pt in contacts:
        for rad in (0.002, 0.016, 0.05):
            ps = pt + rng.normal(size=(80, 3)) * rad
            ps[:, 2] = np.maximum(-1, ps[:, 2])
            near.extend(ps)
    grid = np.vstack((grid, near))
    dense = np.vstack((dense, near))
    ad, yd = feat(dense, bs)
    B = barrier(dense)
    for i in range(22):
        eta, v, grams = solve(grid, bs, eq, bud)
        sl = yd - g - ad @ v
        err = sl - eta * B
        picked = []
        for ii in np.argsort(err):
            if err[ii] > -2e-9 or len(picked) >= 32:
                break
            pt = dense[ii]
            if all(np.linalg.norm(pt - x) > 0.04 for x in picked):
                picked.append(pt)
        if i % 4 == 0:
            print(
                i,
                "eta",
                eta,
                "worst plain",
                sl.min(),
                "ratio",
                min(sl[B > 1e-8] / B[B > 1e-8]),
                "cuts",
                len(picked),
                flush=True,
            )
        if not picked:
            break
        grid = np.vstack((grid, picked))
    print(
        "final",
        tag,
        "eta",
        eta,
        "min excl",
        min(sl[B > 1e-8] / B[B > 1e-8]),
        "eq error",
        np.max(np.abs(eq[0] @ v - eq[1])),
        flush=True,
    )
    p = Path(__file__).resolve().parent
    (p / f"sharp-{tag}.json").write_text(
        json.dumps(dict(D=D, K=K, m=m, h=h, eta=eta, grams=[s.tolist() for s in grams]))
    )


if __name__ == "__main__":
    run(int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), sys.argv[4])
