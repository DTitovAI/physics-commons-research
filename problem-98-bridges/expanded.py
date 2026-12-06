"""Test the additional unlifted templates from the two new certificates."""

from through import *
from spin_seam import atoms
from enhanced_seam import complete
from pencil import PRE, PREV, HERE

ROOT = Path(__file__).resolve().parent


def extended(root=None):
    ans = []
    for k, tag in [(LOW, "lower"), (HIGH, "upper")]:
        original = complete(k, root / (tag + ".pkl") if root else None)
        added = complete(
            k,
            root / (tag + "-extra.pkl") if root else None,
            [ROOT / "bulk" / "bulk.json", ROOT / "walls" / "bulk.json"],
        )
        assert all(np.array_equal(original[j], added[j]) for j in range(1, 4))
        a = Patch(load_json(ROOT / "bulk" / "bulk.json"))
        b = Patch(load_json(HERE / "bulk" / "bulk.json"))
        assert (a.pairs, a.single) == (b.pairs, b.single)
        g = (original[0] + added[0], *original[1:])
        assert len(g[0]) == 8
        ans.append((g, atoms(k, g)))
    return fourth(center(mark(ans)))


if __name__ == "__main__":
    t = Path(sys.argv[1])
    gs = extended(t)
    solve(gs, t / "eight.gz", 51, warm=ROOT / "fourth-signed.json.gz")
