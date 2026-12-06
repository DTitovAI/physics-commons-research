"""Orbit-consistent noncommutative second moments of local spin exchanges.

Products are made after splitting into parity blocks. Insert the inverse
triplet normalization between them. Both factors preserve the symmetry sectors
and individually kill the local singlet vacuum.
"""

from moments import *
from quadratic import pair_signature, blocks_for
from itertools import combinations_with_replacement


def pairs_of_edges(rec, kind="native"):
    groups = [endpoints(v) for v in rec["points"]] + [(tuple(v),) for v in rec["extra"]]
    g, k = sc.pencil(rec)
    active = {
        i
        for i, a in enumerate(groups)
        if tuple(sorted(a)) in [k.groups[j] for j in k.active]
    }
    candidates = set(tuple(t[1:]) for t in rec["operators"] if t[0] in ("p", "v"))
    linked = set(tuple(sorted(t[:2])) for t in candidates)
    ns = len(rec["points"])
    for i, j in combinations(range(ns), 2):
        dist = sum(abs(a - b) for a, b in zip(rec["points"][i], rec["points"][j]))
        if dist <= 1 or (kind == "wide" and dist <= 2):
            candidates.add((i, j, 2))
            if kind in ("full", "wide", "near") and dist == 1:
                for a, b in ((i, j), (j, i)):
                    if b in active:
                        for which in (0, 1):
                            candidates.add((a, b, which))
    orbits = defaultdict(list)
    for u, v in combinations_with_replacement(sorted(candidates), 2):
        same = len(set(u[:2] + v[:2]))
        if same == 4 and kind == "near":
            continue
        if kind == "native" and same == 4 and u[2] == v[2] == 2:
            continue
        orbits[pair_signature(groups, u, v)].append((u, v))
    vals = [a for a in orbits.values() if len(a) >= 2]
    return groups, vals


def compress(pack, sign):
    return sparse.csr_matrix(
        (
            pack["v"][sign],
            (pack["row"][pack["dst"][sign]], pack["col"][pack["dst"][sign]]),
        ),
        shape=(len(pack["di"]),) * 2,
    )


def calc(folder, kind):
    nm = folder.name
    rec = load_json(
        folder / "parent.json" if nm != "cache" else PRE / "bulk-parent.json"
    )
    d = optional_raw(folder)
    f = len(rec["points"])
    groups, orbs = pairs_of_edges(rec, kind)
    tags = sorted(set(u for orb in orbs for pair in orb for u in pair))
    spec = {
        tuple(sorted(tuple(sorted(q)) for q in (tuple(map(tuple, g)) for g in b))): i
        for i, b in enumerate(d["bonds"], 1)
    }
    ids = {
        t: spec.get(tuple(sorted(tuple(sorted(q)) for q in blocks_for(groups, t))))
        for t in tags
    }
    print(
        nm,
        kind,
        "raw edges",
        len(tags),
        "absent",
        sum(k is None for k in ids.values()),
        "products",
        sum(map(len, orbs)),
        "directions",
        sum(len(o) - 1 for o in orbs),
        flush=True,
    )
    return d, orbs, ids, groups, f


if __name__ == "__main__":
    for name in sys.argv[2:]:
        for kind in ("native", "near", "full", "wide"):
            calc(Path(sys.argv[1]) / name, kind)
