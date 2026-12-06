"""Explore non-nearest and non-native paired exchanges. The old coordinates embed exactly."""

from pathlib import Path
import sys

sys.path.insert(
    0, str(Path(__file__).resolve().parent.parent / "problem-98-correlations")
)
from extend import *
from audit_guide import examine
from freeze_correlations import freeze

C = Path(__file__).resolve().parent.parent / "problem-98-correlations"


def setup(stem, snap, kind, qscale, order=2):
    d = jsonload(snap)
    seed = C / "bulk" / "seed.json.gz"
    m = make(stem, "cache", kind, order, 0.55, seed=seed, h=0.09, qscale=qscale)
    if d["products"] == kind and d["order"] == order and d["qscale"] == qscale:
        x = np.array(d["vector"])
    else:
        x = np.zeros(1 + m.num)
        rec = load_json(PRE / "bulk-parent.json")
        _, o = pairs_of_edges(rec, d["products"])
        v = np.asarray(d["vector"])
        z = len(v) - sum(map(len, o))
        if d["order"] == order:
            x[:z] = v[:z]
            assert z == 1 + len(m.tags)
        else:
            _, _, _, at = linear_map(m.paths, [m.mods[0].raw], d["order"], d["center"])
            assert z == 1 + len(at)
            lu = {t: i for i, t in enumerate(m.atoms, 1)}
            x[[0] + [lu[t] for t in at]] = v[:z]
        coeff = {}
        for orbit in o:
            c = v[z : z + len(orbit)]
            coeff.update(zip(orbit, (c - c.mean()) * d["qscale"]))
            z += len(orbit)
        for i, t in enumerate((t for orb in m.orbs for t in orb), len(m.tags) + 1):
            x[i] = coeff.pop(t, 0.0) / qscale
        assert not coeff
    assert d["base"] == m.base and x.size == m.num + 1
    for bl in m.bl:
        bl.aux[0].coeff = m.qcoeff(x)
    return m, x


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stem", type=Path)
    p.add_argument("dest", type=Path)
    p.add_argument("--snap", type=Path, default=C / "bulk" / "guide.json.gz")
    p.add_argument("--kind", default="full")
    p.add_argument("--order", type=int, default=2)
    p.add_argument("--scale", type=float, default=1.35)
    p.add_argument("--iters", type=int, default=425)
    p.add_argument("--nu", type=float, default=50)
    p.add_argument("--steps", type=int, default=44)
    p.add_argument("--limit", type=int, default=190)
    p.add_argument("--audit", action="store_true")
    p.add_argument("--penalty", type=str)
    a = p.parse_args()
    m, x = setup(a.stem, a.snap, a.kind, a.scale, a.order)
    if a.audit:
        print("at", m.base + x[0])
        jwrite(a.dest, examine.examine(m, x))
    elif a.penalty:
        freeze(
            a.stem,
            a.snap,
            a.dest,
            F(a.penalty),
            seed=C / "bulk" / "seed.json.gz",
            prebuilt=(m, x),
        )
    else:
        fit(m, x, a.iters, a.dest, a.nu, 1.0, a.limit, a.steps)
