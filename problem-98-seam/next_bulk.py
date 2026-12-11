"""Identify an internal, translation-cancelling bulk correction missed by the witness."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path
import numpy as np

from cells import HERE, OLD, all_spectators, endpoints, group, groups_at
from certificate import transform
from probe_exchange import collect, weights_and_ceiling


def orbit_signature(points):
    keys = []
    for sym in group():
        pairs = [tuple(transform(p,sym) for p in endpoints(c)) for c in points]
        off = [min(p[axis] for pair in pairs for p in pair) for axis in range(3)]
        off = [x-x%2 for x in off]
        items = [tuple(sorted(tuple(a-b for a,b in zip(p,off)) for p in pair)) for pair in pairs]
        keys.append(tuple(sorted(items)))
    return min(keys)


def connected(pts):
    visited = {0}
    while True:
        new = visited | {j for j,b in enumerate(pts) if any(
            sum(abs(x-y) for x,y in zip(pts[i],b)) == 1 for i in visited)}
        if new == visited:
            return len(visited) == len(pts)
        visited = new


def run(output):
    spec = json.loads((OLD / "bulk/bulk.json").read_text())
    points = json.loads((OLD / "bulk" / spec["parent"]).read_text())["points"]
    matrix_groups = [tuple(tuple(p) for p in pair) for pair in spec["groups"] if len(pair) == 2]
    indexes = [matrix_groups.index(pair) for pair in groups_at(points)]
    assert sorted(indexes) == list(range(9))
    with np.load(HERE / "conditioned-vectors.npz", allow_pickle=False) as src:
        rays = {key:src[key] for key in src.files}
    assert len(rays) == 56
    obs = {}
    def inspect(key, v, wt, occ, norm):
        hist = np.zeros(1<<9,dtype=np.int64)
        patterns = occ[:, indexes] @ (1<<np.arange(9))
        np.add.at(hist, patterns, (v*v)*wt)
        assert int(hist.sum()) == sum(int(a)**2*int(b) for a,b in zip(v,wt))
        for i in range(9):
            low = np.flatnonzero((np.arange(1<<9)&(1<<i)) == 0)
            hist[low] += hist[low+(1<<i)]
        obs[key] = (hist, norm)
    rows, probe = collect(rays, all_spectators(), inspect)
    full = {k:(b,r[:-1]+probe[k]+r[-1:]) for k,(b,r) in rows.items()}
    weights, upper = weights_and_ceiling(full,list(rays))
    assert upper < F(615790,10**6)
    classes = defaultdict(list)
    for ids in combinations(range(9),4):
        pts = [points[i] for i in ids]
        if len({p[2] for p in pts})<2 or len({tuple(p[:2]) for p in pts})<3 or not connected(pts):
            continue
        mask = sum(1<<i for i in ids)
        av = sum(w*int(obs[k][0][mask])/obs[k][1] for k,w in zip(rays,weights) if k in obs)
        classes[orbit_signature(pts)].append((av,ids))
    options = []
    for items in classes.values():
        for a,b in combinations(items,2):
            lo,hi = sorted((a,b))
            options.append((hi[0]-lo[0],hi[1],lo[1]))
    contrast, high, low = max(options)
    assert contrast > 0
    budget = (F(63,100)-upper)/contrast
    assert budget > F(137713173685, 10**12)
    grid=10**10
    floor = contrast.numerator*grid//contrast.denominator
    values = dict(high=list(high),low=list(low),high_coordinates=[points[i] for i in high],
                  low_coordinates=[points[i] for i in low],equal_orbit=True,
                  same_shape_pairs=len(options),denominator=grid,lower_numerator=floor,
                  upper_numerator=floor+1, target="63/100",
                  necessary_sum_of_absolute_coefficients_exceeds="137713173685/1000000000000")
    output.write_text(json.dumps(values,indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    run(args.output)
