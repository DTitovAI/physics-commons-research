"""Optimize the weight that multiplies transitions between total triplet counts."""

from audit_guide import *


def damp(stem, snap, rho=0.92):
    d = jsonload(snap)
    assert d["parents"] == ["weak-layer-target"] and "stationarity" not in d
    m = make(
        stem,
        d["parents"][0],
        d["products"],
        d["order"],
        d["center"],
        h=0.09,
        qscale=d["qscale"],
    )
    assert m.base == 0.63
    for bl in m.bl:
        ns = np.array([i.bit_count() for i in range(1 << 9)])[bl.pat]
        bl.slope *= 0.63 * (ns[bl.row] != ns[bl.col])
    m.raw["base"] = m.base = 0.0
    m.raw["search"] = "damped"
    x = np.array(d["vector"])
    if d.get("search") != "damped":
        x[0] = rho - 1.0
    return m, x


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stem", type=Path)
    ap.add_argument("snap", type=Path)
    ap.add_argument("dest", type=Path)
    ap.add_argument("--rho", type=float, default=0.92)
    ap.add_argument("--nu", type=float, default=95.0)
    ap.add_argument("--iters", type=int, default=500)
    ap.add_argument("--limit", type=int, default=150)
    ap.add_argument("--steps", type=int, default=55)
    a = ap.parse_args()
    m, x = damp(a.stem, a.snap, a.rho)
    y = fit(m, x, a.iters, a.dest, a.nu, 1.0, a.limit, a.steps)
    print("rho trial", 1 + y[0], flush=True)
    for bl in m.bl:
        bl.aux[0].coeff = m.qcoeff(y)
    jwrite(a.dest.with_suffix(".eigs"), examine.examine(m, y))
