"""Rational verification of a separating state for all occupation-only bridges.
Input data are integer vectors and fractions. No numerical minimization is run.
"""

from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "problem-98-correlations"))
from seam import LOW, HIGH, compressed, Patch, load_json, HERE, MIRROR, mapped
from barrier import row
from pencil import group, transform, jsonload, F, jwrite
from collections import defaultdict
from itertools import combinations
import numpy as np


def signature(pairs, indices):
    images = []
    for sym in group():
        t = [[transform(s, sym) for s in pairs[i]] for i in indices]
        offs = tuple(2 * (min(v) // 2) for v in zip(*(s for d in t for s in d)))
        images.append(
            tuple(
                sorted(
                    tuple(sorted(tuple(x - y for x, y in zip(s, offs)) for s in d))
                    for d in t
                )
            )
        )
    return min(images)


def match(data, gs):
    patch = Patch(load_json(HERE / "bulk" / "bulk.json"))
    pairs = patch.pairs
    assert set(LOW + HIGH) == set(range(11)) and all(
        pairs[i][0][2] == int(i in HIGH) for i in range(11)
    )
    mirror = [pairs.index(mapped(d, MIRROR)) for d in pairs]
    assert mirror == [7, 8, 10, 3, 4, 5, 6, 0, 1, 9, 2]
    arms = ({0, 10}, {2, 7})
    old = {s for d in patch.original for s in d}
    assert {i for i, d in enumerate(pairs) if not set(d) <= old} == arms[1]
    assert {mirror[i] for i in arms[1]} == arms[0]
    assert data["mode"] == "balance" and data["features"] == 6
    masses = list(map(F, data["probabilities"]))
    assert (
        1 <= len(masses) == len(data["witness"]) <= 70
        and sum(masses) == 1
        and min(masses) > 0
    )
    count = data.get("templates", 6)
    assert count in (6, 8) and all(len(g[0]) == count for g in gs)
    values = [F(0)] * count
    prob = [defaultdict(F) for g in gs]
    for (tag, vector), p in zip(data["witness"], masses, strict=True):
        assert 0 <= tag < len(gs)
        mats, w, _, states = gs[tag]
        from arm import SECOND

        sites = (LOW, HIGH, SECOND)[tag]
        assert len(vector) == len(states) == (6434, 125, 24309)[tag]
        assert all(type(q) == int and abs(q) <= 4096 for q in vector)
        v = np.asarray(vector, dtype=np.int64)
        assert max(abs(v)) == 4096
        for j, val in enumerate(row(mats, w, v)):
            values[j] += p * val
        # Occupation is diagonal in the unnormalized coupled basis.
        # Reflection is applied to the density by averaging, also for each template.
        occ = sum(
            (((states >> (2 * j)) & 3) != 0).astype(np.int64) << i
            for j, i in enumerate(sites)
        )
        bins = defaultdict(int)
        for pat, c, b in zip(occ, vector, w, strict=True):
            bins[int(pat)] += c * c * int(b)
        norm = sum(bins.values())
        for pat, n_pattern in bins.items():
            rev = sum(((pat >> i) & 1) << mirror[i] for i in range(11))
            for s in [pat, rev]:
                prob[tag][s] += p * F(n_pattern, 2 * norm)
    assert len(set(values)) == 1 and values[0] == F(data["energy"]) < 0
    assert sum(map(lambda q: sum(q.values()), prob)) == 1
    classes = defaultdict(list)
    for n in range(2, 12):
        for t in combinations(range(11), n):
            if not all(set(t) & a for a in arms):
                continue
            mask = sum(1 << k for k in t)
            mass = sum(
                (v for q in prob for pat, v in q.items() if pat & mask == mask), F(0)
            )
            if set(t) & set(LOW) and set(t) & set(HIGH):
                assert mass == 0
            classes[signature(pairs, t)].append((t, mass))
    assert all(len(set(val for t, val in ch)) == 1 for ch in classes.values())
    assert sum(map(len, classes.values())) == 9 * 2**7
    return dict(
        vectors=len(masses),
        templates=count,
        common_energy=str(values[0]),
        estimate=float(values[0]),
        monomials=sum(map(len, classes.values())),
        classes=len(classes),
        free_differences=sum(len(v) - 1 for v in classes.values()),
        pure_layer_terms=sum(
            1
            for ch in classes.values()
            for t, v in ch
            if set(t) <= set(LOW) or set(t) <= set(HIGH)
        ),
    )
