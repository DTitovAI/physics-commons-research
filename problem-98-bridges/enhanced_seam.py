"""Enumerate all noncancelling occupation bridges, including both third sites."""

import separate as sep
from seam import *
from collections import defaultdict
import seam

EXTRA = [((2, 9, 10), (0, 5, 7)), ((2, 3, 6, 10), (0, 4, 5, 7))]


def complete(keep, cache=None, paths=None):
    mats, w, h, st = compressed(keep, cache, paths)

    def occ(t):
        return (
            np.logical_and.reduce([(st >> (2 * keep.index(i)) & 3) != 0 for i in t])
            if set(t) <= set(keep)
            else np.zeros(len(st), bool)
        )

    assert len(h) == 4
    return mats, w, np.vstack([h] + [occ(a) * 1.0 - occ(b) for a, b in EXTRA]), st


if __name__ == "__main__":
    t = Path(sys.argv[1])
    sep.compressed = complete
    sep.discover_proof(t, "balance", 6, t / "complete.gz")
