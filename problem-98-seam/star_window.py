"""Three-layer column with both horizontal triangle tips at each central dimer."""

import argparse
from fractions import Fraction as F
from itertools import product
import json
from math import lcm
from pathlib import Path
import numpy as np


def exchange(basis,i,j):
    where={state:k for k,state in enumerate(basis)}
    mat=np.zeros((len(basis),len(basis)),dtype=np.int64)
    for col,state in enumerate(basis):
        mat[col,col]=state[i]*state[j]
        for step in (-1,1):
            if abs(state[i]+step)<=1 and abs(state[j]-step)<=1:
                other=list(state)
                other[i]+=step
                other[j]-=step
                mat[where[tuple(other)],col]=1
    assert np.array_equal(mat,mat.T)
    return mat


def fixtures():
    for mask in product((0,1),repeat=3):
        centres=[j for j,val in enumerate(mask) if val]
        if not centres:
            continue
        k=len(centres)
        basis=[s for s in product((-1,0,1),repeat=2*k) if sum(s)==0]
        n=len(basis)
        out=np.zeros((5,n,n),dtype=np.int64)
        for j in centres:
            i=centres.index(j)
            onsite,planar=(1,3) if j==1 else (0,2)
            out[onsite]+=np.eye(n,dtype=np.int64)
            out[planar]+=exchange(basis,2*i,2*i+1)
            if j+1 in centres:
                out[4]+=exchange(basis,2*i,2*centres.index(j+1))
        yield mask,out


def prove(weights):
    """Integer characteristic polynomials of scalar spin-one Hamiltonians."""
    from flint import fmpz_mat
    weights=list(map(F,weights))
    denom=lcm(*(v.denominator for v in weights))
    coef=np.array([int(denom*v) for v in weights],dtype=np.int64)
    assert max(map(abs,coef))*30<2**62
    blocks=[]
    for mask,terms in fixtures():
        mat=fmpz_mat(np.einsum("i,ijk->jk",coef,terms).tolist())
        values=(-mat).charpoly().coeffs()
        assert all(v>=0 for v in values) and values[0]>0
        blocks.append(dict(occupied=list(mask),order=mat.nrows(),determinant=str(values[0])))
    ae,am,be,bm,v=weights
    return dict(weights=[str(k) for k in weights], q=str(2*be+bm), h=str(2*v), c=str(1-2*ae-am), blocks=blocks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("charge_record", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    result = prove(["453/10000", "11347/100000", "7/2500", "5673/100000", "9/200"])
    charge = json.loads(args.charge_record.read_text())
    assert len(charge["blocks"]) == 16 and all(r["margin"] > 0 for r in charge["blocks"])
    t, sigma = F(charge["g"]), F(charge["charge"])
    q, c = F(result["q"]), F(result["c"])
    assert F(charge["h"]) == F(result["h"]) and 0 < q < t and sigma > 0 and c > 0
    star_end = (c*t + sigma*q)/(c+sigma)
    rounded = F(615775, 1000000)
    gap = c-(c+sigma)*(rounded-q)/(t-q)
    assert gap > 0
    result.update(interpolated_zero=str(star_end), rounded=str(rounded), gap=str(gap))
    args.output.write_text(json.dumps(result, indent=2) + "\n")
