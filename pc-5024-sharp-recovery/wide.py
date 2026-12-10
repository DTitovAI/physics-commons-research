"""Uniform gap on an interval 210 times the width of the earlier main witness."""
from fractions import Fraction as F
import json
from pathlib import Path
from sympy import Rational
from gap import gram_lower
from pencil import Pencil
from slab import reflectance, run

def run_cover():
    folder=Path(__file__).resolve().parent
    seeds=json.loads((folder/"wide-seeds.json").read_text())
    assert len(seeds)==42
    left=F(5163,1000)
    width=F(1,2000)
    envelope=run()
    roots=[(F(r["root_interval"][0]),F(r["root_interval"][1])) for r in envelope["switches"]]
    assert roots[-2][1]<left and left<roots[-1][0]<roots[-1][1]<left+42*width
    assert envelope["maximizing_masks_in_order"][-2:]==[7,99]
    assert envelope["strictly_increasing_segments"]==7
    physical=[reflectance(m) for m in (7,99)]
    gaps=[]
    certificates=[]
    for j,seed in enumerate(seeds):
        lo=left+j*width; hi=lo+width
        cert,expected=Pencil(seed).certificate(lo,hi)
        interval,lower=gram_lower(cert)
        assert interval==[lo,hi] and expected==lower
        right=Rational(hi.numerator,hi.denominator)
        upper=max(F(a.eval(right)/d.eval(right)) for a,d in physical)
        gap=lower-upper
        gaps.append(gap)
        certificates.append(int(gap*10**6))
    assert min(certificates)==204461
    return {"range":[str(left),str(left+42*width)],"segments":len(gaps),
            "width_ratio_to_previous_main_interval":int(42*width/F(1,10000)),
            "uniform_gap_ppm":min(certificates),"minimum_segment":certificates.index(min(certificates)),
            "segment_floors_ppm":certificates}

if __name__=="__main__":
    print(json.dumps(run_cover(),indent=2))
