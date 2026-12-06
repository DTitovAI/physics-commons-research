"""Proximal cutting planes in the dual of the finite-dimensional certificate search."""

from ritz import *
import clarabel


def opts():
    z = clarabel.DefaultSettings()
    z.max_iter = 80
    z.verbose = False
    z.tol_gap_abs = 2e-10
    z.tol_gap_rel = 2e-9
    z.tol_feas = 1e-9
    z.max_threads = 1
    return z


def step(center, rows, nu, weight, limit, prune=0.5):
    # max ds - nu/2 * ||dy||^2 s.t. ray_i + slope_i * ds + grad_i * dy >= 0
    n = len(rows)
    vals = rows[:, 0] + rows[:, 1:] @ center
    G = rows[:, 2:] * weight
    slopes = rows[:, 1]
    Q = (G @ G.T) / nu
    q = vals.copy()
    A = sparse.vstack(
        [sparse.csc_matrix(-slopes[None, :]), -sparse.eye(n)], format="csc"
    )
    rhs = np.r_[1.0, np.zeros(n)]
    sol = clarabel.DefaultSolver(
        sparse.csc_matrix(np.triu(Q)),
        q,
        A,
        rhs,
        [clarabel.ZeroConeT(1), clarabel.NonnegativeConeT(n)],
        opts(),
    ).solve()
    if str(sol.status) not in ("Solved", "AlmostSolved", "InsufficientProgress"):
        raise RuntimeError(str(sol.status))
    dual = np.maximum(np.asarray(sol.x), 0.0)
    assert abs(dual @ slopes + 1) < 1.0e-4
    dy = (dual @ G) * weight / nu
    inc = vals + rows[:, 2:] @ dy
    ok = slopes < -1.0e-5
    a = min((inc[ok] / (-slopes[ok])).min(), 0.006)
    delta = np.r_[a, dy]
    residuals = inc + a * slopes
    keep = np.argsort(residuals / (1 + np.maximum(dual, 0) ** 0.5 * 500.0))[: limit - 1]
    avg = dual @ rows / dual.sum()
    return (
        center + delta,
        np.vstack((rows[keep], avg)),
        a,
        float(dual @ Q @ dual),
        float(dual.max()),
    )


def fit(m, x, num, dest, nu, scale, limit, steps, metadata=None, extra=None):
    scale = np.broadcast_to(scale, (len(x) - 1,)).copy()
    best = -1.0
    stats = []
    t = now()
    center = x.copy()
    rows = None
    it0 = 0
    reset = 0.2
    for it in range(num):
        nsteps = steps if it % 30 else 3 * steps
        if it == 0:
            nsteps = max(240, nsteps)
        v, planes = m.sweep(x, nsteps, reset)
        mu = float(v.min())
        score = m.base + x[0] + min(0.0, mu * 1.05)
        est = (m.base + x[0]) * 0.865 / (0.865 + max(0.0, -mu))
        rows = planes if rows is None else np.vstack((rows, planes))
        good = score > best
        if good:
            if it and it - it0 < 3:
                nu = max(nu * 0.9, 0.005)
            it0 = it
            best = score
            center = x.copy()
            snap = dict(
                m.raw,
                vector=x.tolist(),
                iteration=it,
                margin=mu,
                guide=float(est),
                merit=float(score),
            )
            snap.pop("guarantee", None)
            if metadata:
                snap.update(metadata)
            jwrite(dest, snap)
        elif it - it0 > 5:
            nu = min(1.045 * nu, 700)
        if it - it0 > 24 and it % 8 == 0:
            best -= min(0.0001, (best - score) * 0.15)
        x, rows, inc, cost, dom = step(center, rows, nu, scale, limit)
        reset = 0.06 if it % 8 == 1 else 0.01
        if it % 5 == 0 or it + 1 == num:
            print(
                "%4d %6.1fs best %.9f trial %.8f min %.7f pred %.6g norm %.3g dual %.3g nu %.3g res %.4g"
                % (
                    it,
                    now() - t,
                    best,
                    m.base + x[0],
                    mu,
                    inc,
                    cost,
                    dom,
                    nu,
                    max(bl.res for bl in m.bl),
                ),
                flush=True,
            )
        if it % 50 == 49 or it + 1 == num:
            saved = jsonload(dest)
            jwrite(dest.with_name(f"{dest.stem}-{it}.gz"), saved)
        if score > 0.71:
            break
    return center


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dir", type=Path)
    p.add_argument("dest", type=Path)
    p.add_argument("--init", type=Path, default=PRE / "bulk-search.json.gz")
    p.add_argument("--nu", type=float, default=23.0)
    p.add_argument("--iters", type=int, default=400)
    p.add_argument("--steps", type=int, default=44)
    p.add_argument("--limit", type=int, default=200)
    p.add_argument("--scale", type=float, default=1.0)
    a = p.parse_args()
    raw = jsonload(a.init)
    m = FastModel(a.dir, raw)
    fit(m, np.array(raw["vector"]), a.iters, a.dest, a.nu, a.scale, a.limit, a.steps)
