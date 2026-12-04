"""Reconstruct Chen–Engel–Glotzer, Eqs. (1),(2),(6),(13), using rational arithmetic."""

import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path


def add(a, b):
    return tuple(x+y for x,y in zip(a,b))


def geometry(u=F(3,160), v=F(3,64), w=F(0)):
    o = (2,2,2)
    p,q,r = (2,-1,-1),(-1,2,-1),(-1,-1,2)
    s = (-2,-2,-2)
    a = (F(27,10)+u,F(21,20)-v,-F(3,20)+2*u+v)
    b = (-F(3,10)-u,F(51,20)+v,F(27,20)-2*u-v)
    c = (F(129,160)-u+2*v+2*w,-F(237,320)+u/2-v+3*w,F(753,320)+u/2-v+w)
    offset = add(a,(F(1,10)+u,-F(1,20)+u+v,-F(1,20)+u-v))
    tet = [[o,p,q,r],[s,p,q,r]]
    return [add(a,b),add(b,c),add(c,a)], tet + [
        [tuple(h-x for h,x in zip(offset,point)) for point in body] for body in tet]


def certificate():
    cell, tetra = geometry()
    points = cell + [p for t in tetra for p in t]
    scale = math.lcm(*(F(x).denominator for p in points for x in p))
    def integer(point):
        return [int(x*scale) for x in point]
    return {"lattice":[integer(p) for p in cell],
            "tetrahedra":[[integer(p) for p in t] for t in tetra]}


if __name__=="__main__":
    directory = Path(sys.argv[1])
    directory.mkdir(exist_ok=True, parents=True)
    (directory/"packing.json").write_text(json.dumps(certificate(),indent=1)+"\n")
