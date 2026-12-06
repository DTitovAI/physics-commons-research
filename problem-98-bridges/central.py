"""Add center-spin operations on both sides of the horizontal seam."""

from marked_seam import *
from spin_seam import project, MIRROR, LocalPencil, add, onsite, jordan, pairs


def triple(polys, A, B, C):
    left = pairs(polys, B, A)
    right = pairs(polys, B, C)
    q = onsite(polys[A])
    return [jordan(q, h) for h in right] + [
        jordan(left[3], right[3]),
        jordan(left[3], right[0]),
        jordan(left[0], right[0]),
        jordan(left[4], right[4]),
    ]


def center(gs):
    patch = Patch(load_json(HERE / "bulk" / "bulk.json"))
    data = []
    for gi, (g, ats) in enumerate(gs):
        keep = (LOW, HIGH)[gi]
        groups = [patch.pairs[i] for i in keep] + patch.single
        sign = [1, -1][gi]
        ends = [(2, 6, 10), (0, 4, 7)][gi]
        out = list(ats)
        for op in triple(patch.pairs, *ends):
            poly = {}
            for part in [op, project(op, MIRROR, {})]:
                for w, v in part.items():
                    add(poly, w, sign * v / 2)
            term = LocalPencil(poly, {}, declared_groups=groups)
            term.active = list(range(term.f))
            term.passive = []
            st, (z, _) = term.matrices(0)
            assert np.array_equal(st, g[3]) and not (z - z.T).nnz
            out.append((z, term.den[0]))
        data.append((g, out))
    return data


if __name__ == "__main__":
    t = Path(sys.argv[1])
    gs = center(mark(obtain(t)))
    solve(gs, t / "center.gz", len(gs[0][1]))
