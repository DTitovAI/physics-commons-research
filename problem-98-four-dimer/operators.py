"""Orbit-equivalent internal products of the dimer triplet projectors."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SEAM = HERE.parent / "problem-98-seam"
sys.path.insert(0, str(SEAM))
from cells import OLD, groups_at
from next_bulk import connected, orbit_signature

CHOSEN = ((1, 3, 6, 8), (0, 1, 2, 7))


@lru_cache(None)
def physical_geometry():
    spec = json.loads((OLD / "bulk/bulk.json").read_text())
    points = json.loads((OLD / "bulk" / spec["parent"]).read_text())["points"]
    declared = [tuple(tuple(p) for p in pair) for pair in spec["groups"] if len(pair) == 2]
    indices = tuple(declared.index(pair) for pair in groups_at(points))
    assert sorted(indices) == list(range(9))
    return points, indices


@lru_cache(None)
def orbit_classes():
    points, _ = physical_geometry()
    groups = defaultdict(list)
    for ids in combinations(range(9), 4):
        pts = [points[i] for i in ids]
        if connected(pts) and len({p[2] for p in pts}) == 2 and len({tuple(p[:2]) for p in pts}) >= 3:
            groups[orbit_signature(pts)].append(ids)
    count = sum(len(group) * (len(group)-1) // 2 for group in groups.values())
    assert count == 27
    return tuple(tuple(group) for group in groups.values())


@lru_cache(None)
def orbit_basis():
    """Span every difference from the 27 pairs, with CHOSEN as the first coordinate."""
    basis = [CHOSEN]
    found = False
    for group in orbit_classes():
        anchor = group[0]
        if CHOSEN[0] in group:
            assert CHOSEN[1] in group
            anchor = CHOSEN[1]
            found = True
        for other in group:
            if other != anchor and (other, anchor) != CHOSEN:
                basis.append((other,anchor))
    assert found and len(set(basis)) == len(basis)
    assert len(basis) == sum(len(group)-1 for group in orbit_classes())
    return basis


def internal_diagonals(occ, pairs):
    _, indices = physical_geometry()
    sites = {ids for pair in pairs for ids in pair}
    projs = {ids: occ[:, [indices[i] for i in ids]].all(axis=1).astype(np.int8) for ids in sites}
    return np.column_stack([projs[left] - projs[right] for left, right in pairs])

