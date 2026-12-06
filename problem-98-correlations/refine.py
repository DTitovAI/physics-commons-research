"""At a chosen h, increase g by rescaling only the planar physical triangles."""

from audit_guide import *
from moments import vterm

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stem", type=Path)
    ap.add_argument("snap", type=Path)
    ap.add_argument("dest", type=Path)
    ap.add_argument("h", type=float)
    ap.add_argument("--iters", type=int, default=420)
    ap.add_argument("--steps", type=int, default=70)
    ap.add_argument("--limit", type=int, default=170)
    ap.add_argument("--nu", type=float, default=24.0)
    ap.add_argument("--seed", type=Path)
    a = ap.parse_args()
    d = jsonload(a.snap)
    m = make(
        a.stem,
        d["parents"][0],
        d["products"],
        d["order"],
        d["center"],
        seed=a.seed,
        h=a.h,
        vertical=False,
        qscale=d["qscale"],
    )
    x = np.array(d["vector"])
    assert len(x) == m.num + 1 and len(m.mods) == 1
    if d.get("search") == "vertical":
        x[0] = 0.0
    fit(m, x, a.iters, a.dest, a.nu, 1.0, a.limit, a.steps)
