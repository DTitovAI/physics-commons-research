"""Try a conditional two-layer proof for a larger adjacent-count coherence factor."""

from audit_guide import *


def diagonal(m, rho):
    mm = m.mods[0]
    d = mm.raw
    groups = d["groups"]

    def pos(x):
        i, j, k = map(min, zip(*x))
        return ((i - j) // 2, (i + j) // 2, k)

    keys = []
    for i, (u, v) in enumerate(d["bonds"], 1):
        if len(u) != 2 or len(v) != 2:
            continue
        a = pos(u)
        b = pos(v)
        if a[2] == b[2] and sum(abs(x - y) for x, y in zip(a, b)) == 1:
            keys.append(i)
    assert len(keys) >= 6
    tab = np.zeros(mm.shape)
    tab[keys, 0] = 0.63 * (1 - rho) / len(keys)
    return keys, tab


def setup(stem, snap, seed, rho):
    d = jsonload(snap)
    m = make(
        stem,
        "cache",
        d["products"],
        d["order"],
        d["center"],
        seed=seed,
        h=0.09,
        qscale=d["qscale"],
    )
    x = np.array(d["vector"])
    change = 0.63 * rho - m.base
    for bl in m.bl:
        bl.base += change * bl.slope
        bl.slope.fill(0)
        bl.slope[bl.di] = -1.0
    keys, tab = diagonal(m, rho)
    m.offset[0] += tab
    m.raw.update(search="dense_lock", damping=rho, base=0.0, bonds_added=keys)
    x[0] = 0.0
    m.base = 0.0
    return m, x


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stem", type=Path)
    ap.add_argument("snap", type=Path)
    ap.add_argument("dest", type=Path)
    ap.add_argument("--seed", type=Path, required=True)
    ap.add_argument("--rho", type=float, default=0.952)
    ap.add_argument("--nu", type=float, default=24.0)
    ap.add_argument("--iters", type=int, default=300)
    ap.add_argument("--limit", type=int, default=172)
    ap.add_argument("--steps", type=int, default=42)
    a = ap.parse_args()
    m, x = setup(a.stem, a.snap, a.seed, a.rho)
    y = fit(m, x, a.iters, a.dest, a.nu, 1.0, a.limit, a.steps)
    print("damped gap", y[0], flush=True)
    for bl in m.bl:
        bl.aux[0].coeff = m.qcoeff(y)
    jwrite(a.dest.with_suffix(".eigs"), examine.examine(m, y))
