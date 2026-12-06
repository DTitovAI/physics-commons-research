"""Look for local obstructions at the target. Only rational replays certify signs."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
B = HERE.parent / "problem-98-bridges"
sys.path.insert(0, str(B))
from bridges import *
from motifs import centres


def setup_target(stem, snap, masks, cost, goal=0.63):
    d = jsonload(snap)
    m, x = setup(stem, snap, d["products"], d["qscale"], d["order"])
    assert len(m.bl) == 16 and sum(bl.n for bl in m.bl) == 184754
    assert len(list(centres(m.mods[0].raw))) == 9
    for bl in m.bl:
        w = sum((bl.pat & mask == mask).astype(float) for mask in masks) / len(masks)
        bl.base += (goal - m.base) * bl.slope
        bl.base[bl.di] += cost * bl.scale * w
        bl.slope[:] = 0
        bl.slope[bl.di] = -1.0
    x[0] = 0
    if d.get("masks") == masks and d.get("charge") == cost and d.get("goal") == goal:
        x[0] = d["vector"][0]
    m.raw.update(goal=goal, mode="incidence", charge=cost, masks=masks)
    m.base = 0.0
    return m, x


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stem", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--snap", type=Path, default=B / "walls" / "guide.json.gz")
    p.add_argument("--masks", nargs="+", type=int, default=[367, 380])
    p.add_argument("--charge", type=float, default=1.0)
    p.add_argument("--nu", type=float, default=14)
    p.add_argument("--steps", type=int, default=38)
    p.add_argument("--limit", type=int, default=165)
    p.add_argument("--iters", type=int, default=200)
    p.add_argument("--audit", action="store_true")
    a = p.parse_args()
    print("Test", a.masks, a.charge, flush=True)
    m, x = setup_target(a.stem, a.snap, a.masks, a.charge)
    if a.audit:
        print(x[0], flush=True)
        jwrite(a.out, examine.examine(m, x))
    else:
        fit(m, x, a.iters, a.out, a.nu, 1.0, a.limit, a.steps)
