"""Reflect the one-sided rational weights, then jointly optimize the two sides."""

from audit_guide import *
from collections import defaultdict


def reflect(stem, spec, parent, name):
    m0 = optional_raw(stem / "mirror")
    gs = [tuple(map(tuple, g)) for g in m0["groups"]]
    raw = {k: m0[k] for k in ("base", "groups", "bonds")}
    raw["vector"] = [0.0]
    raw["terms"] = []
    lookup = {
        tuple(sorted(tuple(sorted(map(tuple, g))) for g in b)): i
        for i, b in enumerate(m0["bonds"], 1)
    }
    products = defaultdict(float)
    for sign in [1, -1]:

        def flip(g):
            return tuple(sorted((i, j, k * sign) for i, j, k in g))

        dest = [gs.index(flip(g)) for g in spec["groups"]]
        edge = [0] + [lookup[tuple(sorted(flip(g) for g in b))] for b in spec["bonds"]]
        bits = [
            sum(1 << v for j, v in enumerate(dest) if x >> j & 1)
            for x in range(1 << len(dest))
        ]
        for w, i, a, j, b in spec["terms"]:
            raw["terms"].append([edge[i], bits[a], edge[j], bits[b]])
            raw["vector"].append(0.5 * w / spec["denominator"])

        def transfer(t):
            i, j, k = t
            return (
                9 if i == 8 and sign == -1 else i,
                9 if j == 8 and sign == -1 else j,
                k,
            )

        for op, w in zip(
            parent["operators"], joined.quantize(parent, F(spec["coupling"]))
        ):
            if op[0] != "jordan":
                continue
            a, b, c, d = map(transfer, op[1:])
            products[tuple(sorted([a, b]))] += 0.5 * float(w)
            products[tuple(sorted([c, d]))] -= 0.5 * float(w)
    jwrite(name, raw)
    return products


def init(stem, source, seed, h):
    p = reflect(
        stem,
        load_json(source / "bulk.json"),
        load_json(source / "bulk-parent.json"),
        seed,
    )
    m = make(stem, "mirror", "native", 2, 0.60, seed=seed, h=h, qscale=1.2)
    x = np.zeros(m.num + 1)
    pos = len(m.tags) + 1
    for orb in m.orbs:
        for z in orb:
            x[pos] = p.pop(z, 0.0) / m.qscale
            pos += 1
    assert not p
    assert np.max(np.abs(x[len(m.tags) + 1 :] * m.qscale - m.qcoeff(x))) < 1.0e-8
    return m, x


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stem", type=Path)
    ap.add_argument("source", type=Path)
    ap.add_argument("dest", type=Path)
    ap.add_argument("--seed", type=Path, required=True)
    ap.add_argument("--h", type=float, default=0.045)
    ap.add_argument("--nu", type=float, default=20.0)
    ap.add_argument("--iters", type=int, default=360)
    ap.add_argument("--limit", type=int, default=175)
    ap.add_argument("--steps", type=int, default=44)
    a = ap.parse_args()
    m, x = init(a.stem, a.source, a.seed, a.h)
    y = fit(m, x, a.iters, a.dest, a.nu, 1.0, a.limit, a.steps)
    print("g trial", m.base + y[0], flush=True)
    for bl in m.bl:
        bl.aux[0].coeff = m.qcoeff(y)
    jwrite(a.dest.with_suffix(".eigs"), examine.examine(m, y))
