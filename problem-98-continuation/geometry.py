"""Periodic quotient tests for a family of local Hamiltonian decompositions."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations,product
from pathlib import Path
import json,sys

PREVIOUS=Path(__file__).resolve().parent.parent/'problem-98-mixed'
sys.path.insert(0,str(PREVIOUS))
from certificate import group,transform,dimer_at
from mixed_cells import endpoints


def quotient_index(period,site):
    # Upper triangular relations (a,0,0), (b,d,0), (c,e,f) on even translations.
    a,b,c,d,e,f=period
    residues=tuple(x%2 for x in site)
    u,v,w=(x//2 for x in site)
    k,w=divmod(w,f);u-=k*c;v-=k*e
    k,v=divmod(v,d);u=(u-k*b)%a
    return ((u*d+v)*f+w)*8+4*residues[0]+2*residues[1]+residues[2]


def periods(n):
    for a in range(1,n+1):
        if n%a:continue
        for d in range(1,n//a+1):
            if n%(a*d):continue
            f=n//(a*d)
            for b,c,e in product(range(a),range(a),range(d)):
                yield a,b,c,d,e,f


def images(cell):
    sites={q for center in cell['points'] for q in endpoints(center)}|set(map(tuple,cell['extra']))
    return [tuple(transform(site,sym) for site in sites) for sym in group()]


def embeds(period,family):
    return all(len(pts)==len({quotient_index(period,p) for p in pts}) for pts in family)


def bonds(period):
    a,_,_,d,_,f=period
    res=[defaultdict(int) for _ in range(3)]
    def add(t,s,p):
        i,j=sorted((quotient_index(period,s),quotient_index(period,p)))
        assert i!=j
        res[t][i,j]+=1
    for u,v,w in product(range(2*a),range(2*d),range(2*f)):
        for other in ((u+1,v,w),(u,v+1,w)):
            add(1,(u,v,w),other)
        if (u-v)%2:continue
        pair=dimer_at(u,v,w)
        add(0,*pair)
        for i,j in product(pair,dimer_at(u,v,w+1)):
            add(2,i,j)
    n=8*a*d*f
    assert list(map(lambda row:sum(row.values()),res))==[n//2,2*n,2*n]
    return [dict(row) for row in res]


if __name__=='__main__':
    source=PREVIOUS/'cell-59665.json'
    record=json.loads((source if source.exists() else PREVIOUS/'cell.json').read_text())
    all_images=images(record)
    for n in range(2,10):
        passes=[period for period in periods(n) if embeds(period,all_images)]
        print(8*n,len(passes),passes[:10])
