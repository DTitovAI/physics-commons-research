import make as a, proj as p, numpy as np, sys, json
from fractions import Fraction as Q
from scipy.linalg import qr
import scipy.optimize as so


def both(paths, t, w, dest, size=20000, fixed=None):
    pairs = [a.getfac(i) for i in paths] if fixed is None else [fixed]
    h = np.array([a.projh(*f) for f in pairs])
    P = p.probs
    A = p.ae(float(t)) / p.m
    p.probs = lambda z: np.array([25 - 21 * z, 1 + 3 * z, 5 - z]) / 256
    B = p.ae(float(w)) / p.m
    p.probs = P
    den = np.maximum(np.max(abs(A), axis=1), 1.0e-12)
    AT = A / den[:, None]
    BT = B / den[:, None]
    _, R, J = qr(AT.T, mode="economic", pivoting=True)
    J = J[: sum(abs(np.diag(R)) > 1.0e-7)]
    n = len(J)
    g = len(paths)
    U = np.r_[-AT[J], h, np.ones((1, p.n))].T
    V = AT[J, 0] - BT[J, 0]
    # common shortfall y >= 0 and y >= mean(white) - mean(local)
    C = np.c_[U, np.ones(p.n)]
    C = np.r_[C, np.r_[V, np.zeros(g + 1), -1][None, :]]
    sol = so.linprog(
        np.r_[np.zeros(n + g), -1, 0],
        C,
        np.zeros(p.n + 1),
        np.r_[np.zeros(n), np.ones(g), 0, 0][None, :],
        [1.0],
        bounds=[(None, None)] * n + [(0, None)] * g + [(None, None), (0, None)],
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
        },
    )
    if not sol.success:
        raise ValueError(sol.message)
    wt = sol.x[n : n + g]
    dual = np.zeros(len(A))
    dual[J] = sol.x[:n] / den[J]
    print(
        "weights",
        wt,
        "minima",
        np.min(dual @ A - wt @ h),
        np.min(dual @ B - wt @ h),
        flush=True,
    )
    if min(np.min(dual @ A - wt @ h), np.min(dual @ B - wt @ h)) < 0:
        return

    def mix(mats):
        root = np.hstack([z * np.sqrt(m) for z, m in zip(mats, wt) if m > 0])
        return np.rint(root.T * size).astype("i8").tolist()

    M = {str(c): mix([k[0][j] for k in pairs]) for j, c in enumerate(p.c)}
    L = mix([k[1] for k in pairs])
    if fixed is None:
        return both(
            ["rounded"],
            t,
            w,
            dest,
            size,
            ([np.array(M[str(c)]).T / size for c in p.c], np.array(L).T / size),
        )
    tb = np.load("eqs.npz")
    y1, y2 = np.split(dual, 2)

    def table(y, h):
        c = tb["arr_" + str(h + 2)]
        b = tb["arr_" + str(h + 3)]
        return np.rint(y[c] / b[c] * size**2).astype("i8").tolist()

    d = dict(
        replacement=str(Q(t)),
        pair=table(y1, 0),
        star=table(y2, 4),
        conditional=M,
        two=L,
    )
    with open(dest, "w") as f:
        json.dump(d, f, separators=(",", ":"))
        f.write("\n")


if __name__ == "__main__":
    both(sys.argv[5:], sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]))
