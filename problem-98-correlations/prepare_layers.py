"""Use existing one-plane and mixed anchors as seeds for a joint search."""

from pencil import *


def warm(key, dst):
    spec = load_json(PREV / (key + ".json"))
    par = load_json(PREV / spec["parent"])
    g, k = sc.pencil(par)
    assert F(spec["coupling"]) == g
    dst.mkdir(exist_ok=True, parents=True)
    seed = dict(
        base=float(g),
        groups=spec["groups"],
        bonds=spec["bonds"],
        terms=[t[1:] for t in spec["terms"]],
        vector=[0.0] + [t[0] / spec["denominator"] for t in spec["terms"]],
    )
    jwrite(dst / "seed.gz", seed)
    jwrite(dst / "parent.json", par)
    build(dst / "parent.json", dst / "seed.gz", dst)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    for nm in sys.argv[2:]:
        warm(nm, root / nm)
