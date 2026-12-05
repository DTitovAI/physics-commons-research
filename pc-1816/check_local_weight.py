"""Exact finite-behavior checks of the local subbehavior in the proof."""
from fractions import Fraction as F
from itertools import product
from math import prod
import json


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def basis(v):
    n=dot(v,v)
    return [tuple(F(i==j)-F(2*v[i]*v[j],n) for i in range(3)) for j in range(3)]


def ensemble(normals):
    return [(F(1,3*len(normals)),v) for n in normals for v in basis(n)]


def run():
    A=[ensemble([(1,1,1),(1,2,3)]),ensemble([(1,2,0),(2,1,-1)]),
       ensemble([(1,0,3),(2,2,1),(-1,1,2)])]
    B=[ensemble([(1,0,0)]),ensemble([(1,1,1),(1,-2,1)]),
       ensemble([(2,3,1),(1,1,2),(1,-1,0)])]
    q={(i,a,y,b):3*w*dot(v,z)**2 for i,ens in enumerate(A) for a,(_,v) in enumerate(ens)
       for y,meas in enumerate(B) for b,(w,z) in enumerate(meas)}
    local={u:F(0) for u in q};total=F(0);tested=0
    for labels in product(*(range(len(ax)) for ax in A)):
        weights,vs=zip(*(A[i][a] for i,a in enumerate(labels)))
        r=[abs(dot(vs[i],vs[(i+1)%3])) for i in range(3)]
        d=sum(x*x for x in r)+2*prod(r)-1
        w=max(d,F(0))**2/128
        total+=prod(weights)*w
        for y,meas in enumerate(B):
            mins=[min(q[i,a,y,b] for i,a in enumerate(labels)) for b in range(len(meas))]
            epsilon=sum(mins)
            assert epsilon>=w
            tested+=1
            if w:
                for b,m in enumerate(mins):
                    z=prod(weights)*w*m/epsilon
                    for i,a in enumerate(labels):
                        local[i,a,y,b]+=z
    assert total>=F(1,2592)
    assert all(z>=0 and z<=A[i][a][0]*q[i,a,y,b] for (i,a,y,b),z in local.items())
    for i,ai in enumerate(A):
        for y,by in enumerate(B):
            assert sum(local[i,a,y,b] for a in range(len(ai)) for b in range(len(by)))==total
    return {'exact_exclusion_checks':tested,'alice_outcomes':list(map(len,A)),'bob_outcomes':list(map(len,B)),
            'certified_mass_lower_bound':'1/2592','constructed_mass_exceeds_bound':True,
            'all_entries_dominated_exactly':True}

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
