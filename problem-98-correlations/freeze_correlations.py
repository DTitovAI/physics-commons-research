"""Convert the numerical coordinates to rational orbit differences. No spectral assumptions."""

from audit_guide import reconstruct
from moments import fast_signatures
from pencil import *
from collections import defaultdict
from hashlib import sha256

GRID = 10**8


def freeze(
    stem,
    snap,
    target,
    penalty,
    seed=None,
    replace_g=None,
    replace_h=None,
    prebuilt=None,
):
    d = jsonload(snap)
    assert len(d["parents"]) == 1 and not d.get("stationarity")
    energy = d.get("diagonal") == "identity" and "goal" in d
    dense = d.get("search") == "dense_lock"
    if energy:
        assert penalty > 0 and d["goal"] == 0.63
        replace_g = F(63, 100)
    damped = d.get("search") == "fixed_damping" or dense
    if damped:
        from dense_lock import setup, diagonal

        if prebuilt is not None:
            m, x = prebuilt
        elif dense:
            m, _ = setup(stem, snap, seed, d["damping"])
        else:
            from lock import locked

            m, _ = locked(stem, snap, d["damping"])
        x = np.array(d["vector"])
        rho = F(str(d["damping"]))
        assert 0 < rho < 1 and penalty < 0
        replace_g = F(63, 100)
    elif prebuilt is not None:
        m, x = prebuilt
    elif energy:
        from extend import make

        m = make(
            stem,
            "cache",
            d["products"],
            d["order"],
            d["center"],
            seed=seed,
            h=d["h"],
            qscale=d["qscale"],
        )
        x = np.array(d["vector"])
    else:
        m, x = reconstruct(stem, snap, seed)
    raw = m.mods[0].raw
    nm = d["parents"][0]
    source = PRE / "bulk-parent.json" if nm == "cache" else stem / nm / "parent.json"
    obj = load_json(source)
    trial = F(round((m.base + x[0]) * 1000000), 1000000)
    vertical = d.get("search") == "vertical"
    g = (
        (F(obj["rational_certificate"]["g"]) if vertical else trial)
        if replace_g is None
        else replace_g
    )
    h = (trial if vertical else F(str(d["h"]))) if replace_h is None else replace_h
    physical_g = g * rho if dense else g
    parent = joined.physical_record(obj, physical_g)
    weights = joined.quantize(parent, physical_g)
    ops = parent["operators"]
    if vertical or nm not in ("cache", "planar-target"):
        vi = [i for i, op in enumerate(ops) if op[0] == "v"]
        assert vi
        for i in vi:
            weights[i] = h / len(vi)
    if dense:
        from mixed_cells import endpoints

        keys, diag = diagonal(m, float(rho))
        assert keys == d["bonds_added"] and len(keys) == 8
        ids = {tuple(sorted(endpoints(pt))): i for i, pt in enumerate(obj["points"])}
        for z in keys:
            i, j = (
                ids[tuple(sorted(tuple(p) for p in block))]
                for block in raw["bonds"][z - 1]
            )
            ops.append(["p", i, j, 2])
            weights.append(g * (1 - rho) / len(keys))
    elif damped:
        assert h == F(9, 100) and not obj["extra"]
        for i, op in enumerate(list(ops)):
            if op[0] == "p":
                assert op[-1] in (0, 1)
                v = weights[i]
                weights[i] = v * (1 + rho) / 2
                ops.append(["p", op[1], op[2], 1 - op[3]])
                weights.append(v * (1 - rho) / 2)
    ints = [int(w * GRID) for w in weights]
    assert all(a == w * GRID for a, w in zip(ints, weights, strict=True))
    if d.get("products"):
        coeff = iter(m.qcoeff(x))
        for orb in m.orbs:
            vals = [next(coeff) for _ in orb]
            assert abs(sum(vals)) < 1.0e-9
            pivot = np.argmax(np.abs(vals))
            for i, (pq, value) in enumerate(zip(orb, vals)):
                n = round(value * GRID)
                if i != pivot and n:
                    ops.append(["jordan", *map(list, pq + orb[pivot])])
                    ints.append(n)
        assert next(coeff, None) is None
    parent["rational_certificate"] = dict(g=str(g), denominator=GRID, numerators=ints)
    table = m.weights(x)[0]
    if dense:
        table -= diag
    if not vertical and nm not in ("cache", "planar-target"):
        from moments import vterm

        rec = load_json(source)
        h0 = sum(
            w
            for w, op in zip(
                joined.quantize(rec, F(rec["rational_certificate"]["g"])),
                rec["operators"],
            )
            if op[0] == "v"
        )
        table -= vterm(m.mods[0], float(d["h"]) - float(h0))
    pairs = [tuple(map(int, z)) for z in np.argwhere(np.abs(table) > 1e-15)]
    groups = defaultdict(list)
    for key, em in zip(fast_signatures(raw, pairs), pairs, strict=True):
        groups[key].append(em)
    terms = []
    for a in groups.values():
        assert abs(sum(table[b] for b in a)) < 1e-9, (a, sum(table[b] for b in a))
        pivot = max(a, key=lambda b: abs(table[b]))
        for b in a:
            n = round(table[b] * GRID)
            if b != pivot and n:
                terms.append([n, *b, *pivot])
    target.mkdir(parents=True, exist_ok=True)
    fp = target / "bulk-parent.json"
    jwrite(fp, parent)
    f = len(parent["points"])
    spec = dict(
        parent=fp.name,
        parent_sha256=sha256(fp.read_bytes()).hexdigest(),
        coupling=str(g),
        interlayer=str(h),
        groups=raw["groups"],
        bonds=raw["bonds"],
        denominator=GRID,
        terms=terms,
        per_dimer_lift=str(penalty / f),
        per_square_penalty="0",
        constant_lift="0",
        square_masks=[],
    )
    if damped:
        spec["damping"] = str(rho)
    if energy:
        spec.update(per_dimer_lift="0", constant_lift=str(penalty))
    jwrite(target / "bulk.json", spec)
    print(
        "point",
        g,
        h,
        "penalty",
        penalty,
        "operators",
        len(ops),
        "conditional",
        len(terms),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stem", type=Path)
    ap.add_argument("snap", type=Path)
    ap.add_argument("target", type=Path)
    ap.add_argument("penalty", type=F)
    ap.add_argument("--seed", type=Path)
    ap.add_argument("--g", type=F)
    ap.add_argument("--h", type=F)
    a = ap.parse_args()
    freeze(a.stem, a.snap, a.target, a.penalty, a.seed, a.g, a.h)
