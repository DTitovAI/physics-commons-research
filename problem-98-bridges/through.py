"""Condition central-spin operators on a fourth occupied spectator and test both projections."""

from central import *


def fourth(gs):
    data = []
    for gi, (g, ats) in enumerate(gs):
        keep = (LOW, HIGH)[gi]
        out = list(ats)
        for pos in [(3, 5), (9, 5)]:
            q = ((g[3] >> (2 * keep.index(pos[gi]))) & 3) != 0
            for j, (z, den) in enumerate(ats[24:33]):
                y = z.multiply(q[:, None]).tocsr()
                # Two oriented terms are odd under the change of the marked side.
                if gi == 1 and pos[0] == 3 and j in (2, 4):
                    y = -y
                y.eliminate_zeros()
                assert not (y - y.T).nnz
                out.append((y, den))
        data.append((g, out))
    return data


if __name__ == "__main__":
    t = Path(sys.argv[1])
    gs = fourth(center(mark(obtain(t))))
    solve(
        gs, t / "fourth-signed.gz", 51, warm=Path(__file__).with_name("trimer.json.gz")
    )
