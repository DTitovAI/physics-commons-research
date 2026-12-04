"""Exact rational checks of translation lengths accessible to a matched-circle survey."""
import itertools
import json
import math
from fractions import Fraction as F


def first_gap(bands):
    """Infimum invisible length, with closed intervals of known completeness.

    Also return an invisible witness in the first open gap.
    """
    if not bands:
        return F(0), F(1,1000)
    assert all(0 <= a < b for a,b in bands)
    width = max(b-a for a,b in bands)
    last = width
    intervals = sorted((a/k,b/k) for a,b in bands for k in range(1,int(b//width)+1))
    for left,right in intervals:
        if left > last:
            return last,(last+left)/2
        last = max(last,right)
    return last, last+width/2


def detected(d,bands):
    return any(max(1,math.ceil(a/d)) <= math.floor(b/d) for a,b in bands)


def single_band(a,b):
    return b/max(1, math.ceil(a/(b-a)))


def angular_power(d, cells):
    return sum(area*max((p for a,b,p in bands if detected(d,[(a,b)])),default=0)
               for area,bands in cells)


def run():
    intervals = [(F(i,20),F(j,20)) for i,j in itertools.combinations(range(21),2)]
    for a,b in intervals:
        floor, witness = first_gap([(a,b)])
        assert floor==single_band(a,b) and not detected(witness,[(a,b)])
    checks=0
    candidate_lengths = [F(k,101) for k in range(1,103)]
    for one,two in itertools.combinations(intervals[::3],2):
        bands=[one,two]
        floor,witness = first_gap(bands)
        assert not detected(witness,bands)
        assert all(detected(d,bands) for d in candidate_lengths if d<=floor)
        checks+=1
    # A full-sky search reports completeness in two disjoint radius bands.
    bands=[(F(3,20),F(1,4)),(F(1,2),F(3,5))]
    # A second example has calibrated orientation-dependent marginal power.
    cells=[(F(7,10),[(F(1,3),F(1,2),F(19,20))]),
           (F(3,10),[(F(2,3),F(5,6),F(9,10))])]
    lengths=[F(1,10),F(2,9),F(3,10),F(2,5),F(9,20),F(3,5),F(7,10)]
    floors=[first_gap([v])[0] for v in bands]
    union,witness=first_gap(bands)
    basis=((0,1,1),(1,0,1),(1,1,0))
    shortest_sq=min(sum(sum(coef[j]*basis[j][i] for j in range(3))**2 for i in range(3))
                    for coef in itertools.product(range(-3,4),repeat=3) if any(coef))
    assert shortest_sq==2
    return {"single_bands_exact":len(intervals),"two_band_cases":checks,
            "example_bands":[[str(a),str(b)] for a,b in bands],
            "individual_systole_floors":list(map(str,floors)),
            "joint_systole_floor":str(union),"first_gap_witness":str(witness),
            "orientation_example":[[str(d),str(angular_power(d,cells))] for d in lengths],
            "fcc_unit_shortest_squared":shortest_sq,
            "ellipsoid_volume_gain_over_shortest_axis":str(F(1,2)*F(3,4)/F(1,2)**3)}


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
