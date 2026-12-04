"""Exact certificate of fixed-cell, translation-only rigidity for every finite period."""
import json
from fractions import Fraction
from itertools import product
from pathlib import Path

from contacts import axes, contacts, cross, dot
from packing import certificate

WEIGHTS = (1, 7, 1, 1, 1, 4, 4, 1, 1, 1, 1, 4, 1, 3, 6,
           1, 1, 2, 1, 1, 4, 1, 1, 1, 1, 1, 1, 1, 1, 5)
E1, E2, ZERO = (1,0,0), (0,1,0), (0,0,0)
N1, N2, N4 = (1,-1,1), (1,1,-1), (-1,1,1)
N3, N5, N6 = (1,1,-5), (1,-5,1), (-5,1,1)


def neg(v):
    return tuple(-x for x in v)


def det(a,b,c):
    return dot(a,cross(b,c))


def margin(rows, pack):
    """Chebyshev radius per body's translation, in integer witness coordinates."""
    cell, bodies = pack['lattice'], pack['tetrahedra']
    radii = []
    for i,j,m,n in rows:
        v = [sum(s*b[k] for s,b in zip(m,cell)) for k in range(3)]
        for a in axes(bodies[i],bodies[j]):
            p = [dot(a,w) for w in bodies[i]]
            q = [dot(a,w)+dot(a,v) for w in bodies[j]]
            slacks = (max(p)-min(q), max(q)-min(p))
            assert min(slacks)>=0
            for direction,slack in zip((a,neg(a)),slacks):
                if slack==0:
                    assert direction==n
                else:
                    radii.append(Fraction(slack,2*sum(map(abs,a))))
    return min(radii)


def mod_rank(rows, periods, prime=101):
    """Independent finite tests; the all-period proof is in README.md."""
    cells = list(product(*(range(p) for p in periods)))
    index = {r:k for k,r in enumerate(cells)}
    size = 12*len(cells)
    pivots = {}
    for r in cells:
        for i,j,m,n in rows:
            s = tuple((x+h)%p for x,h,p in zip(r,m,periods))
            v = [0]*size
            for k,nk in enumerate(n):
                v[12*index[r]+3*i+k] -= nk
                v[12*index[s]+3*j+k] += nk
            for k in range(size):
                c=v[k]%prime
                if not c:
                    continue
                if k not in pivots:
                    inv=pow(c,-1,prime)
                    pivots[k]=[x*inv%prime for x in v[k:]]
                    break
                for t,h in enumerate(pivots[k],k):
                    v[t] = (v[t]-c*h)%prime
    return len(pivots), size


def verify():
    rows = contacts()
    assert len(rows)==len(WEIGHTS) and min(WEIGHTS)>0
    balance=[[0]*3 for _ in range(4)]
    for (i,j,_,n),w in zip(rows,WEIGHTS):
        for k in range(3):
            balance[i][k] -= w*n[k]
            balance[j][k] += w*n[k]
    assert not any(any(v) for v in balance)
    edges=set(rows)
    for m,n in [((-1,1,0),N1),(ZERO,N2),((0,1,-1),N4)]:
        assert all((i,j,m,n) in edges for i,j in ((0,2),(0,3),(1,2)))
    assert (0,2,(0,1,0),N1) in edges
    assert (1,3,(-1,0,-1),N3) in edges and (1,3,(0,0,-1),N3) in edges
    # Once the members of each dimer translate together, its internal edges
    # enforce orthogonality to the indicated shift, for either dimer.
    for i,j,s in [(0,1,1),(2,3,-1)]:
        for m,n in [(E1,(1,3,-1)),(E2,(-1,1,3)),((1,-1,0),N2)]:
            assert (i,j,tuple(s*h for h in m),tuple(s*h for h in n)) in edges
    for m,n in [((-1,0,0),N5),((0,0,-1),N3),((-1,1,-1),N6)]:
        assert (0,3,m,n) in edges
    determinants=dict(dimer=det(N1,N2,N4), x=det(N1,N3,(1,3,-1)),
                      z0=det(N1,N2,N5), zminus=det(N3,N4,N6))
    assert all(determinants.values())
    h=(-2,1,-1)
    assert cross((-1,1,3),N2)==tuple(2*v for v in h)
    assert dot(N1,h) and dot(N5,h)
    rank_tests = []
    for periods in [(1,1,1),(2,1,1),(1,2,1),(1,1,2),(2,2,2),(3,2,2),(4,3,2)]:
        rank, size = mod_rank(rows,periods)
        assert size-rank==3
        rank_tests.append(dict(periods=periods,rank_mod_101=rank,unknowns=size))
    pack = certificate()
    assert json.loads((Path(__file__).parent/'submission'/'packing.json').read_text())==pack
    return dict(contacts=[dict(i=i,j=j,m=m,n=n,weight=w) for (i,j,m,n),w in zip(rows,WEIGHTS)],
                balance=balance,determinants=determinants,increment_direction=h,
                h_projections=[dot(N1,h),dot(N5,h)],
                strict_radius_integer_coordinates=str(margin(rows,pack)),finite_rank_tests=rank_tests)


if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
