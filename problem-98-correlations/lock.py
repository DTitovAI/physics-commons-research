"""Maximize the minimum local energy per triplet at a prescribed damping."""

from damped import *


def locked(stem, snap, rho):
    m, x = damp(stem, snap, rho)
    for bl in m.bl:
        bl.base += (rho - 1.0) * bl.slope
        bl.slope.fill(0)
        bl.slope[bl.di] = -1.0
    x[0] = 0.0
    m.raw.update(search="fixed_damping", damping=rho)
    return m, x


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stem", type=Path)
    ap.add_argument("snap", type=Path)
    ap.add_argument("dest", type=Path)
    ap.add_argument("--rho", type=float, default=0.924)
    ap.add_argument("--nu", type=float, default=37.0)
    ap.add_argument("--iters", type=int, default=480)
    ap.add_argument("--limit", type=int, default=155)
    ap.add_argument("--steps", type=int, default=54)
    a = ap.parse_args()
    m, x = locked(a.stem, a.snap, a.rho)
    y = fit(m, x, a.iters, a.dest, a.nu, 1.0, a.limit, a.steps)
    print("damped gap", y[0], flush=True)
    for bl in m.bl:
        bl.aux[0].coeff = m.qcoeff(y)
    jwrite(a.dest.with_suffix(".eigs"), examine.examine(m, y))
