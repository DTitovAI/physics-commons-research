"""Check each proposed Ritz minimum against a fresh restarted eigensolver."""

import moments as mo
from moments import *


def examine(m, x, raw=False):
    cs = [m.coefs(x[1:])] if raw else [sc.sub_sums(M, "down") for M in m.weights(x)]
    results = []
    for bl in m.bl:
        j = 0 if raw else bl.j
        op = bl.matrix(x[0], cs[j])
        assert abs((op - op.T).data).max(initial=0) < 3.0e-10
        t = now()

        # An absolute stopping rule prevents excessive work at the zero boundary.
        def apply(v):
            y = np.empty(bl.n)
            engine.lib.step(bl.n, *fargs(op.data, op.indices, op.indptr, v, y))
            return y - v * 0.07

        b = LinearOperator(op.shape, matvec=apply, dtype=float)
        ev, vec = eigsh(
            b,
            k=1,
            which="SA",
            tol=2.0e-6,
            v0=bl.rng.normal(size=bl.n),
            ncv=60,
            maxiter=3000,
        )
        u = vec[:, 0]
        e = ev[0] + 0.07
        res = np.linalg.norm(op @ u - e * u)
        print(
            j,
            bl.tag,
            bl.n,
            "min %.10f" % e,
            "res %.2g" % res,
            "time %.2f" % (now() - t),
            flush=True,
        )
        results.append((j, bl.tag, float(e), float(res)))
    for j in sorted(set(r[0] for r in results)):
        print("cell", j, "worst", min(z[2] for z in results if z[0] == j), flush=True)
    return results


def load(stem, d, seed):
    if "parents" not in d:
        return Model(stem / "cache", d), True
    paths = [stem / v for v in d["parents"]]
    raws = [optional_raw(p) for p in paths]
    if seed:
        raws[-1] = jsonload(seed)
    model = Joint(paths, raws, d["order"], d["center"], d["portions"][0], h=d["h"])
    assert model.base == d["base"]
    return model, False


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stem", type=Path)
    p.add_argument("snap", type=Path)
    p.add_argument("--seed", type=Path)
    a = p.parse_args()
    d = jsonload(a.snap)
    m, b = load(a.stem, d, a.seed)
    print("trial g", d["base"] + d["vector"][0], "approx", d["margin"])
    results = examine(m, np.array(d["vector"]), b)
    jwrite(a.snap.with_suffix(".eigs"), results)
