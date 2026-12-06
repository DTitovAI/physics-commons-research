"""Several types of local positive operators exchanging all common conditional moments."""

from bundle import *
from itertools import product, combinations
from math import lcm
from collections import defaultdict
from mixed_cells import endpoints, apices
from layer_identity import verify_simple_parent


def shape(kind):
    x = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)]
    if kind == "cube":
        return x + [(u, v, 1) for u, v, z in x]
    if kind == "roof":
        return x + [(0, -1, 0), (2, 0, 0), (0, 0, 1), (1, 0, 1)]
    if kind == "window":
        return x + [(0, -1, 0), (2, 0, 0), (0, 0, 1), (1, 0, 1), (0, -1, 1)]
    if kind == "star":
        return x + [(0, -1, 0), (2, 0, 0), (0, 0, 1), (0, 0, -1)]
    if kind == "skew":
        return x + [(0, 0, 1), (0, 0, -1), (1, 0, 1), (0, -1, 1)]
    if kind == "fan":
        return x + [(0, 0, 1), (0, 0, -1), (1, 0, 1), (1, 0, -1)]
    if kind == "plane9":
        return [(i, j, 0) for i in range(-1, 2) for j in range(-1, 2)]
    if kind == "flat":
        return x + [(0, -1, 0), (-1, 1, 0), (1, 2, 0), (2, 0, 0)]
    if kind == "apron":
        return x + [(0, -1, 0), (-1, 1, 0), (1, 2, 0), (2, 0, 0), (0, 0, 1)]
    if kind == "hook":
        return x + [(0, -1, 0), (2, 0, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1)]
    raise KeyError(kind)


def simplex(points, g=F(3, 5), h=F(9, 100), extra=()):
    n = len(points)
    groups = [endpoints(cell) for cell in points] + [(p,) for p in extra]
    q = [["q", j] for j in range(n)]
    planar = []
    vert = []
    for i, p in enumerate(points):
        for j, a in enumerate(groups):
            for k, s in enumerate(a):
                if s in apices(p):
                    planar.append(["p", i, j, k if j < n else 3])
        for j in range(i):
            if p[:2] == points[j][:2] and abs(p[2] - points[j][2]) == 1:
                vert.append(["v", i, j, 2])
    if not vert:
        h = F(0)
    ops = q + planar + vert
    w = (
        [F(1, n)] * n
        + [2 * g / len(planar)] * len(planar)
        + ([h / len(vert)] * len(vert) if vert else [])
    )
    den = lcm(*(r.denominator for r in w))
    rec = dict(
        points=points,
        extra=list(extra),
        operators=ops,
        rational_certificate=dict(
            g=str(g), denominator=den, numerators=[int(v * den) for v in w]
        ),
    )
    if not extra:
        try:
            verify_simple_parent(rec, g, h)
        except ValueError as e:
            if "Local spins coincide" not in str(e):
                raise
            print("use support for sides >=6,6,4", e, flush=True)
    return rec


def newcell(stem, nm, order=2):
    os.environ.update(
        PC98_EXPANDED="yes", PC98_PAIR_TRANSFER="yes", PC98_CROSS_LAYER="yes"
    )
    dst = stem / nm
    dst.mkdir(exist_ok=True)
    rec = simplex(shape(nm))
    g, k = sc.pencil(rec)
    bonds = sc.bond_data(rec, k, True)
    terms = sc.features(k, bonds, order)
    raw = dict(
        groups=k.groups,
        bonds=bonds,
        terms=terms,
        base=float(g),
        vector=[0.0] * (len(terms) + 1),
    )
    print(
        nm,
        "edges",
        len(bonds),
        "variables",
        len(terms),
        "passive",
        k.passive,
        flush=True,
    )
    jwrite(dst / "parent.json", rec)
    jwrite(dst / "seed.gz", raw)
    build(dst / "parent.json", dst / "seed.gz", dst)


if __name__ == "__main__":
    for nm in sys.argv[2:]:
        newcell(Path(sys.argv[1]), nm)
