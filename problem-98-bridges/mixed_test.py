"""Include a mixed-layer projection that freezes the entire {0,10} arm."""

from expanded import *
from spin_seam import atoms
from scipy import sparse

EXTRA_KEEP = [1, 2, 3, 4, 5, 6, 7, 9]


def more(root=None):
    gs = extended(root)
    paths = [
        PREV / "unrestricted.json",
        PREV / "target-energy.json",
        PRE / "bulk.json",
        HERE / "bulk" / "bulk.json",
        HERE / "energy" / "bulk.json",
        HERE / "nine" / "bulk.json",
        ROOT / "bulk" / "bulk.json",
        ROOT / "walls" / "bulk.json",
    ]
    x = complete(EXTRA_KEEP, root / "mixed8.pkl" if root else None, paths)
    assert not x[2].any()
    z = sparse.csr_matrix((len(x[1]), len(x[1])), dtype=np.int64)
    return gs + [(x, [(z, 1)] * 51)]


if __name__ == "__main__":
    t = Path(sys.argv[1])
    gs = more(t)
    solve(gs, t / "mixed-eight.gz", 51, warm=ROOT / "fourth-signed.json.gz")
