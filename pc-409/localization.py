"""Certify a frequency barrier for upper-edge branches meeting the half-weight test."""
from fractions import Fraction as F
import json
from pathlib import Path
import argparse

import numpy as np
from scipy.linalg import eigh
from flint import acb, arb

from gap import exact, entries, inertia
from strip import matrices


def weight_bound(p,energy,delta,sparse):
    h,j=matrices(float(p))
    eig,vec=eigh(h-np.diag(j*float(energy)),check_finite=False)
    order=np.argsort(abs(eig))
    center=F(float(eig[order[0]]))
    sep=F(int(800000*abs(eig[order[1]])),1000000)
    if sep-abs(center)<=0 or delta>=sep:
        return None
    below=inertia(12,sparse,energy,sep)
    above=inertia(12,sparse,energy,-sep)
    if below is None or above is None or above-below!=1:
        return None
    # The complex dyadics of the proposed vector are exact inputs to Arb.
    v=np.column_stack((vec[:36,order[0]],vec[36:,order[0]])).ravel()
    q=[acb(float(x.real),float(x.imag)) for x in v]
    norm2=sum(abs(x)**2 for x in q)
    w=sum(abs(x)**2 for x in q[-12:])/norm2
    e,lam=exact(energy),exact(center)
    residual=[(6-lam-(e if i%2==0 else -e))*x for i,x in enumerate(q)]
    for i,k,x in sparse:
        residual[i]+=x*q[k]
        residual[k]+=x.conjugate()*q[i]
    err=(sum(abs(x)**2 for x in residual)/norm2).sqrt()
    return w+exact(delta/sep)+err/exact(sep-abs(center))


def prove(energy):
    stack=[(F(0),F(1))]
    off,on,depth=0,0,0
    largest=arb(0)
    while stack:
        l,r=stack.pop()
        p=(l+r)/2
        d=5*(r-l)
        sp=entries(12,p)
        a,b=inertia(12,sp,energy,d),inertia(12,sp,energy,-d)
        if a is not None and a==b:
            off+=1
        elif d<F(1,100):
            bound=weight_bound(p,energy,d,sp)
            if bound is not None and bound<arb(1)/2:
                on+=1
                largest=largest.max(bound)
            else:
                assert p.denominator<=1<<35
                stack.extend(((l,p),(p,r)))
                continue
        else:
            stack.extend(((l,p),(p,r)))
            continue
        depth=max(depth,(r-l).denominator.bit_length()-1)
    return dict(energy=str(energy),inertia_intervals=off,weight_intervals=on,
                deepest_bisection=depth,upper_weight_ceiling=str(largest.upper()),
                maximum_possible_common_width_ticks=376388)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--save',type=Path,required=True)
    args=ap.parse_args()
    result=prove(F(3376390,10**6))
    print(json.dumps(result))
    args.save.write_text(json.dumps(result,indent=2)+'\n')
