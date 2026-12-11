"""Exact Rayleigh inequalities for the physical four-dimer corrections."""
import argparse
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from operators import CHOSEN, HERE, SEAM, internal_diagonals, orbit_basis, orbit_classes, physical_geometry
from cells import T, all_spectators
from probe_exchange import collect
from verify_ceiling import weights_and_ceiling


def physical_rows(rays, pairs):
    values = {}
    def inspect(name, vector, metric, occ, norm):
        diag = internal_diagonals(occ, pairs)
        bound = sum(int(x)**2 * int(y) for x, y in zip(vector, metric, strict=True))
        assert bound < 2**62 and np.abs(diag).max() <= 1
        squares = vector**2 * metric
        assert int(squares.sum()) == bound
        values[name] = [F(int(n)) / norm for n in (squares @ diag)]
    original, extra = collect(rays, all_spectators(), inspect)
    rows = {}
    for key,(b,features) in original.items():
        physical = values[key] if key.startswith("bulk") else [F(0)]*len(pairs)
        rows[key] = (b,features[:-1] + extra[key] + physical + features[-1:])
    return rows


def enclosure(value, digits=12):
    grid = 10**digits
    lo = value.numerator * grid // value.denominator
    return [lo,lo+1,grid]


def contrast():
    with np.load(SEAM/"conditioned-vectors.npz",allow_pickle=False) as data:
        rays = {k:data[k] for k in data.files}
    pairs = [p for orbit in orbit_classes() for p in combinations(orbit,2)]
    full = physical_rows(rays,pairs)
    n = len(pairs)
    rows = {k:(b,r[:-(n+1)]+r[-1:]) for k,(b,r) in full.items()}
    keys = list(rays)
    weights,upper = weights_and_ceiling(rows, keys)
    slopes = [sum(w*full[k][1][j] for k,w in zip(keys,weights,strict=True))
              for j in range(55,55+n)]
    chosen = next((s if p==CHOSEN else -s) for p,s in zip(pairs,slopes,strict=True) if set(p)==set(CHOSEN))
    best = max(range(n),key=lambda j:abs(slopes[j]))
    strongest = pairs[best] if slopes[best]>0 else tuple(reversed(pairs[best]))
    expected_previous = json.loads((SEAM/"conditioned-ceiling.json").read_text())
    assert enclosure(upper)[:2] == [expected_previous["lower_numerator"],expected_previous["upper_numerator"]]
    _,mapping = physical_geometry()
    return dict(physical_site_permutation=mapping,same_shape_pairs=n,basis_size=len(orbit_basis()),
                baseline_upper=enclosure(upper),prior_named_pair=CHOSEN,
                prior_named_pair_physical_slope=enclosure(chosen),strongest_physical_pair=strongest,
                max_absolute_slope=enclosure(abs(slopes[best])),
                necessary_coefficient_mass_at_063=enclosure((F(63,100)-upper)/abs(slopes[best])),
                necessary_coefficient_mass_at_0616=enclosure((F(616,1000)-upper)/abs(slopes[best])))


def cap(file,fields):
    with np.load(file, allow_pickle=False) as data:
        rays = {k:data[k] for k in data.files}
    pairs = orbit_basis()[:fields]
    audit_pairs = ([p for orbit in orbit_classes() for p in combinations(orbit,2)]
                   if fields==len(orbit_basis()) else pairs)
    full = physical_rows(rays, pairs + audit_pairs)
    rows = {k:(b,r[:55+len(pairs)]+r[-1:]) for k,(b,r) in full.items()}
    keys = list(rays)
    weights, upper = weights_and_ceiling(rows, keys)
    assert all(w >= 0 for w in weights)
    for j in range(55+len(pairs),55+len(pairs)+len(audit_pairs)):
        assert sum(w*full[k][1][j] for k,w in zip(keys,weights,strict=True)) == 0
    assert sum(w*rows[k][0] for k,w in zip(keys,weights,strict=True)) == upper-T
    assert upper < F(616,1000)
    return dict(vectors=len(keys),constraints_cancelled=len(keys)-1, fields=fields,
                basis_pairs=pairs,all_pair_cancellations=len(audit_pairs),upper=enclosure(upper),target_excluded="77/125",
                positive_multipliers=sum(w>0 for w in weights))


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--vectors",type=Path)
    parser.add_argument("--fields",type=int,choices=(1,15),default=15)
    args=parser.parse_args()
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    result=cap(args.vectors,args.fields) if args.vectors else contrast()
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    print(args.output.name,result.get("upper",result.get("max_absolute_slope")))

