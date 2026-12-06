"""Test 11 unpenalized cells and their mirrors on fixed singlet and triplet subspaces."""

from exact import R, B, C, Path, sys, F
from seam import (
    compressed,
    normalized,
    PRE,
    PREV,
    Patch,
    load_json,
    target_parent,
    projected_matrix,
    TARGET,
    enable,
    jwrite,
    jsonload,
    mapped,
    MIRROR,
)
from barrier import row
from separate import solve_rows
import numpy as np
from scipy.optimize import linprog
from scipy.sparse.linalg import eigsh, LinearOperator
from scipy import sparse
from hashlib import sha256
import pickle, time

U = R.parent / "problem-98-faces"
paths = [
    PREV / "unrestricted.json",
    PREV / "target-energy.json",
    PRE / "bulk.json",
    C / "bulk/bulk.json",
    C / "energy/bulk.json",
    C / "nine/bulk.json",
    B / "bulk/bulk.json",
    B / "walls/bulk.json",
    U / "edge/bulk.json",
    U / "coherence/bulk.json",
    R / "bulk/bulk.json",
]


def prepare(indices, mask=None, cache=None, orig=None):
    enable()
    if indices in ("L", "H"):
        from seam import LOW, HIGH

        keys = LOW if indices == "L" else HIGH
        if orig:
            name = "lower" if indices == "L" else "upper"
            blocks = [
                compressed(keys, orig / (name + ".pkl"), paths[:6]),
                compressed(keys, orig / (name + "-extra.pkl"), paths[6:8]),
                compressed(keys, cache / (name + "-novel.pkl"), paths[8:]),
            ]
            assert all(
                np.array_equal(z[j], blocks[0][j]) for z in blocks for j in (1, 3)
            )
            return sum((z[0] for z in blocks), []), blocks[0][1], blocks[0][3]
        g = compressed(keys, None, paths)
        return g[0], g[1], g[3]
    keep = [int(j, 16) for j in indices]
    assert sorted(keep) == keep
    if mask is None:
        if orig and indices in ("12345678", "12345679"):
            prefix = "second" if indices.endswith("8") else "mixed8"
            g = compressed(keep, orig / (prefix + ".pkl"), paths[:8])
            h = compressed(keep, cache / ("ext" + indices + ".pkl"), paths[8:])
            assert len(g[0]) == 8 and all(
                np.array_equal(a, b) for a, b in zip(g[1:], h[1:], strict=True)
            )
            return g[0] + h[0], g[1], g[3]
        g = compressed(keep, cache / (indices + ".pkl") if cache else None, paths)
        return g[0], g[1], g[3]
    assert set((5, 9)) <= set(keep) and 0 <= mask < 4
    file = cache / (indices + "-" + str(mask) + ".pkl") if cache else None
    if file and file.is_file():
        with file.open("rb") as f:
            return pickle.load(f)
    mats = []
    for path in paths:
        spec = load_json(path)
        patch = Patch(spec)
        rec = target_parent(path, spec)
        pair = []
        for sym in patch.orientations:
            s, a, d, w = projected_matrix(
                spec, rec, TARGET, patch, sym, keep, passive=(5, 9), mask=mask
            )
            if not pair and not mats:
                states, weights, geom = s, w, (patch.pairs, patch.single)
            assert (patch.pairs, patch.single) == geom
            assert np.array_equal(w, weights) and np.array_equal(s, states)
            pair.append((a, d))
        mats.append(pair)
        print("fresh", indices, mask, path.parent.name, len(states), flush=True)
    result = (mats, weights, states)
    if file:
        with file.open("wb") as f:
            pickle.dump(result, f, protocol=5)
    return result


if __name__ == "__main__":
    for tag in sys.argv[3:]:
        j, k = (tag.split("-") + [None])[:2]
        z = prepare(j, int(k) if k else None, Path(sys.argv[1]), Path(sys.argv[2]))
        print("ready", tag, len(z[1]), flush=True)
        del z
