"""Direct optimization at the target, including the eigenstate identity. This is exploratory."""

from audit_guide import *


def fix_target(m, x, energy):
    goal = 0.09 if m.raw.get("search") == "vertical" else 0.63
    dg = goal - m.base
    for bl in m.bl:
        bl.base += dg * bl.slope
        bl.slope.fill(0)
        bl.slope[bl.di] = -bl.scale if energy else -1.0
    m.raw["goal"] = goal
    m.raw["diagonal"] = "identity" if energy else "charge"
    m.raw["base"] = m.base = 0.0
    x[0] = 0.0
    return m, x


def run(a):
    if a.station:
        m, x = station(a.stem, a.snap, a.seed, 0.63, 0.09, 1.0)
    else:
        m, x = reconstruct(a.stem, a.snap, a.seed)
    m, x = fix_target(m, x, a.energy)
    x = fit(m, x, a.iters, a.dest, a.nu, 1.0, a.limit, a.steps)
    print("trial floor", x[0], "stationary", x[-1] if a.station else None)
    for bl in m.bl:
        bl.aux[0].coeff = m.qcoeff(x)
        if a.station:
            bl.aux[1].coeff = m.ncoeff(x)
    pred = examine.examine(m, x)
    jwrite(a.dest.with_suffix(".eigs"), pred)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stem", type=Path)
    ap.add_argument("snap", type=Path)
    ap.add_argument("dest", type=Path)
    ap.add_argument("--seed", type=Path)
    ap.add_argument("--iters", type=int, default=350)
    ap.add_argument("--steps", type=int, default=44)
    ap.add_argument("--limit", type=int, default=140)
    ap.add_argument("--nu", type=float, default=40.0)
    ap.add_argument("--energy", action="store_true")
    ap.add_argument("--station", action="store_true")
    run(ap.parse_args())
