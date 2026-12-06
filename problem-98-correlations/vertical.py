"""At fixed g=0.63 optimize h in a layer with one incident passive vertical dimer."""

from moments import *


def verticalize(m):
    assert len(m.mods) == 1
    mm = m.mods[0]
    tab = sc.sub_sums(vterm(mm, 1.0), "down")
    for bl in m.bl:
        slope = np.zeros_like(bl.base)
        engine.lib.fill(len(bl.v), *bl.terms, *fargs(tab, slope))
        bl.slope = slope
    m.base = m.raw["base"] = m.raw["h"]
    m.raw["search"] = "vertical"
    return m


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stem", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--iters", type=int, default=650)
    p.add_argument("--steps", type=int, default=48)
    p.add_argument("--order", type=int, default=2)
    p.add_argument("--p", type=float, default=0.60)
    p.add_argument("--limit", type=int, default=150)
    p.add_argument("--nu", type=float, default=85.0)
    a = p.parse_args()
    path = a.stem / "weak-layer-target"
    m = verticalize(Joint([path], [optional_raw(path)], a.order, a.p, h=0.026))
    fit(m, np.zeros(m.num + 1), a.iters, a.out, a.nu, 1.0, a.limit, a.steps)
