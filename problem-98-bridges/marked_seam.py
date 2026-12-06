"""Two-end spin terms conditional on the orbit-equivalent occupied spectators."""

from spin_seam import *


def mark(gs):
    result = []
    for gi, (g, ats) in enumerate(gs):
        keep = (LOW, HIGH)[gi]
        ends = ({2, 10}, {0, 7})[gi]
        sts = g[3]
        features = []
        for f in FACES + EXTRA:
            spectators = sorted(set(f[gi]) - ends)
            mask = np.ones(len(sts), dtype=np.int64)
            for i in spectators:
                mask *= ((sts >> (2 * keep.index(i))) & 3) != 0
            for k, (z, den) in enumerate(ats):
                y = z.multiply(mask[:, None]).tocsr()
                y.eliminate_zeros()
                assert not (y - y.T).nnz
                features.append((y, den))
        result.append((g, features))
    return result


if __name__ == "__main__":
    t = Path(sys.argv[1])
    gs = mark(obtain(t))
    solve(gs, t / "marked.gz", 24)
