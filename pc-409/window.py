"""Locate the two separated edge branches away from the strip anticrossing."""
import argparse
import json
import math
from pathlib import Path
from scipy.optimize import brentq
from strip import spectrum


def solve_window(lo,hi,high=False):
    bottom=(.6555,.704) if high else (.557,.65265)
    top=(.616,.6526) if high else (.6554,.720)
    # Certificate indices are zero-based among positive finite-strip bands.
    # Index 11 is the twelfth band and index 12 is the thirteenth.
    band=12 if high else 11
    def endpoint(energy,bracket):
        return brentq(lambda p:spectrum(p)[0][band]-energy,*bracket)
    # Offset frequency endpoints so a one-tick enclosure can still straddle them.
    left_lo=math.floor(1e6*endpoint((lo-2)/1e6,bottom))
    left_hi=math.ceil(1e6*endpoint((hi+2)/1e6,bottom))
    right_lo=math.floor(1e6*endpoint((hi+2)/1e6,top))
    right_hi=math.ceil(1e6*endpoint((lo-2)/1e6,top))
    return {'window_microt':[lo,hi],'lower':[left_lo,left_hi,band],
            'upper':[right_lo,right_hi,band]}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('lo',type=int)
    p.add_argument('hi',type=int)
    p.add_argument('output',type=Path)
    p.add_argument('--above-minigap',action='store_true')
    a=p.parse_args()
    d=solve_window(a.lo,a.hi,a.above_minigap)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(d,indent=2)+'\n')
    print(d)
