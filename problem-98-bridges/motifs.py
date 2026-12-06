"""Search for necessary local occupation motifs at the physical exchanges."""

from bridges import *


def centres(raw):
    for d in raw["groups"]:
        if len(d) == 2:
            x, y, z = map(min, zip(*d))
            yield ((x - y) // 2, (x + y) // 2, z)


def motifs(raw, mode):
    pts = list(centres(raw))
    d = {q: 1 << i for i, q in enumerate(pts)}
    ans = set()
    for u, v, z in pts:
        for a, b in ((1, 0), (0, 1), (-1, 0), (0, -1)):
            for t in (1, -1):
                bottom = (u, v, z)
                top = (u, v, z + t)
                assert mode == "walls"
                keys = (bottom, (u + a, v + b, z), top, (u + a, v + b, z + t))
                if all(k in d for k in keys):
                    ans.add(sum(d[w] for w in keys))
    return sorted(ans)


def anchor(m, x, mode, strength, goal=0.63):
    masks = motifs(m.mods[0].raw, mode)
    assert masks
    print("masks", masks, flush=True)
    for bl in m.bl:
        w = sum((bl.pat & mask == mask).astype(float) for mask in masks) / len(masks)
        bl.base += (goal - m.base) * bl.slope
        bl.base[bl.di] += strength * bl.scale * w
        bl.slope.fill(0.0)
        bl.slope[bl.di] = -1.0
    x[0] = 0.0
    m.raw.update(goal=goal, mode=mode, charge=strength, masks=masks)
    m.base = 0.0
    return m, x


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stem", type=Path)
    p.add_argument("dest", type=Path)
    p.add_argument("--snap", type=Path, default=C / "bulk" / "guide.json.gz")
    p.add_argument("--mode", choices=("walls",), default="walls")
    p.add_argument("--charge", type=float, default=0.32)
    p.add_argument("--iters", type=int, default=240)
    p.add_argument("--nu", type=float, default=22)
    p.add_argument("--steps", type=int, default=36)
    p.add_argument("--limit", type=int, default=160)
    p.add_argument("--audit", action="store_true")
    a = p.parse_args()
    d = jsonload(a.snap)
    m, x = setup(a.stem, a.snap, d["products"], d["qscale"], d["order"])
    m, x = anchor(m, x, a.mode, a.charge)
    if d.get("mode") == a.mode and d.get("charge") == a.charge:
        x[0] = d["vector"][0]
    if a.audit:
        jwrite(a.dest, examine.examine(m, x))
    else:
        fit(m, x, a.iters, a.dest, a.nu, 1.0, a.limit, a.steps)
