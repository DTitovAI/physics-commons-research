"""Enumerate diagonal corrections invisible on the three positive compressions."""

from arms import *
from seam_proof import signature
from itertools import combinations
from collections import defaultdict
from projection import LocalPencil
from certificate import onsite

TAG = "01234678A"


def family():
    p = Patch(load_json(paths[0]))
    keep = [int(x, 16) for x in TAG]
    groups = [p.pairs[i] for i in keep] + p.single
    b = LocalPencil(onsite(groups[0]), {}, declared_groups=groups)
    b.active = list(range(len(keep)))
    b.passive = []
    st, z = b.states(0)
    w = 1 + (z.astype(np.int64) % 2)
    subspaces = [{1, 2, 3, 4, 5, 6, 7, 8, 9}, {1, 2, 3, 4, 6, 8, 9, 10}, {0, 4, 5, 7}]
    rev = [p.pairs.index(mapped(g, MIRROR)) for g in p.pairs]
    subspaces += [{rev[i] for i in s} for s in subspaces]
    table = defaultdict(list)
    for k in range(2, 12):
        for S in combinations(range(11), k):
            if not any(set(S) <= s for s in subspaces):
                table[signature(p.pairs, S)].append(S)
    rows = []

    def idx(S):
        return sum(1 << i for i in S)

    pats = np.arange(2048)

    def q(S):
        return sum(
            ((pats & a) == a).astype(np.int64)
            for a in (idx(S), idx([rev[i] for i in S]))
        )

    occ = sum((((st >> (2 * t)) & 3) != 0).astype(int) << k for t, k in enumerate(keep))
    possible = np.unique(occ)
    for eq in table.values():
        # Pairwise differences, not only a spanning tree, for selecting a useful direction.
        for a, c in combinations(eq, 2):
            v = q(a) - q(c)
            if np.any(v[possible]):
                rows.append((a, c, v))
    return (
        st,
        w,
        occ,
        rows,
        dict(
            terms=sum(len(s) for s in table.values()),
            classes=len(table),
            differences=sum(len(s) - 1 for s in table.values()),
        ),
    )


def report():
    st, w, occ, rows, stats = family()
    ref = jsonload(R / ("failure-" + TAG + ".gz"))
    u = np.asarray(ref["vector"], dtype=np.int64)
    assert len(st) == len(u) == 92377
    bins = np.zeros(2048, dtype=np.int64)
    np.add.at(bins, occ, w * u * u)
    norm = int(bins.sum())
    a = [(F(int(x @ bins), 2 * norm), s, t) for s, t, x in rows]
    print(stats, len(a))
    if a:
        print("max", sorted(a, key=lambda x: -abs(x[0]))[:4])
        print(
            "rank",
            np.linalg.matrix_rank(np.stack([x[np.unique(occ)] for a, b, x in rows])),
        )


if __name__ == "__main__":
    report()
