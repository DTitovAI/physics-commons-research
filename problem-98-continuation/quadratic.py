"""Overlapping scalar exchanges and coherent single-triplet transfers on a local cell."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations,product
from pathlib import Path
from fractions import Fraction as F
import argparse,json,sys
import numpy as np
from scipy import sparse

from geometry import PREVIOUS
from certificate import group,transform,add,dot,onsite
import certificate,fast_search,verify_mixed
from conditional import add_conditionals
from gauges import extend
from mixed_cells import Mixed,shapes,endpoints

BASE_ATOMS=certificate.local_atoms

def jordan(a,b):
    """Exact real part of AB for Hermitian real Pauli polynomials, i.e. (AB+BA)/2."""
    out={}
    for wa,x in a.items():
        for wb,y in b.items():
            paulis={t[:3]:t[3] for t in wa}
            phase=0
            for t in wb:
                site,other=t[:3],t[3]
                old=paulis.get(site)
                if old is None:
                    paulis[site]=other
                elif old==other:
                    del paulis[site]
                else:
                    phase+=1 if old+other in ('XY','YZ','ZX') else -1
                    paulis[site]=({'X','Y','Z'}-{old,other}).pop()
            if phase%2==0:
                add(out,tuple(sorted((*s,c) for s,c in paulis.items())),x*y*(1 if phase%4==0 else -1))
    return out


def blocks_for(groups,bond):
    i,j,side=bond
    return groups[i],groups[j] if side in (2,3) else (groups[j][side],)


def hop_poly(groups,i,j):
    # (Q_i-Q_j)^2 projects onto the one-triplet pair sector.
    pi,pj=onsite(groups[i]),onsite(groups[j])
    proj=pi.copy()
    for w,x in pj.items():add(proj,w,x)
    for w,x in jordan(pi,pj).items():add(proj,w,-2*x)
    dd={}
    for a,b in product(range(2),repeat=2):
        for w,x in dot((groups[i][a],),(groups[j][b],)).items():add(dd,w,(-1)**(a+b)*x)
    return jordan(proj,dd)


def expanded_atoms(points,extra,operators):
    groups=[endpoints(p) for p in points]+[(tuple(p),) for p in extra]
    normal=[op for op in operators if op[0] not in ('jordan','hop','markers','physical_gauge')]
    old=iter(BASE_ATOMS(points,extra,normal))
    @lru_cache(None)
    def bond(data):
        return dot(*blocks_for(groups,data))
    @lru_cache(None)
    def pair(a,b):
        return jordan(bond(a),bond(b))
    @lru_cache(None)
    def hop(i,j):
        return hop_poly(groups,i,j)
    @lru_cache(None)
    def marked(spec):
        i,j,*edge=spec
        return jordan(jordan(onsite(groups[i]), onsite(groups[j])), bond(tuple(edge)))
    out=[]
    for name,*v in operators:
        if name=='jordan':
            terms=((1,pair(tuple(v[0]),tuple(v[1]))),(-1,pair(tuple(v[2]),tuple(v[3]))))
        elif name=='physical_gauge':
            den,words=v
            out.append({tuple(tuple(t) for t in w):F(n,den) for n,w in words});continue
        elif name=='markers':
            terms=((1,marked(tuple(v[0]))),(-1,marked(tuple(v[1]))))
        elif name=='hop':
            terms=[(F(m),hop(a,b)) for m,a,b in v[0]]
        else:
            out.append(next(old));continue
        poly={}
        for factor,p in terms:
            for w,x in p.items():add(poly,w,factor*x)
        out.append(poly)
    return out


def enable():
    certificate.local_atoms=fast_search.local_atoms=verify_mixed.local_atoms=expanded_atoms


def pair_signature(groups,a,b):
    edges=[blocks_for(groups,bond) for bond in (a,b)]
    images=[]
    for sym in group():
        transformed=[[tuple(sorted(transform(s,sym) for s in block)) for block in edge] for edge in edges]
        origin=tuple(x-x%2 for x in min(s for edge in transformed for block in edge for s in block))
        def relative(block):
            return tuple(tuple(x-o for x,o in zip(s,origin)) for s in block)
        images.append(tuple(sorted(tuple(sorted(relative(block) for block in edge)) for edge in transformed)))
    return min(images)


def transfers(cell):
    active=sorted(cell.active_dimers)
    orbits=defaultdict(list)
    for i,j in combinations(active,2):
        pair=(cell.sitegroups[i],cell.sitegroups[j])
        seen=defaultdict(set)
        for sym in group():
            blocks=[[transform(p,sym) for p in group0] for group0 in pair]
            origin=tuple(t-t%2 for t in min(s for block in blocks for s in block))
            sign=1
            normalized=[]
            for group0 in blocks:
                if group0[0]>group0[1]:sign*=-1
                normalized.append(tuple(sorted(tuple(x-o for x,o in zip(p,origin)) for p in group0)))
            seen[tuple(sorted(normalized))].add(sign)
        key=min(seen)
        orbits[key].append((i,j,0 if len(seen[key])==2 else next(iter(seen[key]))))
    ops=[]
    for entries in orbits.values():
        if not entries[0][2]:
            ops.extend([[(1,i,j)] for i,j,_ in entries])
        else:
            i,j,s=entries[0]
            ops.extend([[(1,k,l),(-t*s,i,j)] for k,l,t in entries[1:]])
    for terms in ops:
        # The individual endpoint exchanges connect the excluded vacuum but
        # the one-triplet projector eliminates it before applying the operator.
        mats=[]
        for w,i,j in terms:
            ii,jj=cell.offsets[i],cell.offsets[j]
            ci=(cell.states>>ii)&3;cj=(cell.states>>jj)&3
            ids=np.flatnonzero((ci==0)^(cj==0))
            dest=cell.lookup[cell.states[ids]+((cj[ids]-ci[ids])<<ii)+((ci[ids]-cj[ids])<<jj)]
            assert np.all(dest>=0)
            mats.append(sparse.csr_matrix((np.full(len(ids),float(w)),(dest,ids)),shape=(cell.dim,cell.dim)))
        cell.add(['hop',[list(t) for t in terms]],'gauge',sum(mats[1:],mats[0]))


def add_quadratic(cell,mode,limit):
    ops={}
    for name,m in zip(cell.names,cell.parts):
        if name[0] in ('p','v','w'):ops[tuple(name[1:])]=m
    if mode=='neighbors':
        for i,j in combinations(range(cell.n),2):
            if sum(abs(x-y) for x,y in zip(cell.points[i],cell.points[j]))==1:
                if (i,j,2) not in ops and (j,i,2) not in ops:
                    ops[(i,j,2)]=cell.exchange(i,j,2,2)
    orbits=defaultdict(list)
    for a,b in combinations(ops,2):
        if len(set(a[:2]+b[:2]))!=3:continue
        orbits[pair_signature(cell.sitegroups,a,b)].append((a,b))
    kernels=[]
    for group0 in orbits.values():
        if len(group0)>1:
            kernels.extend((g,group0[0]) for g in group0[1:])
    if limit and len(kernels)>limit:
        # Prioritize motifs crossing between planes in the current shape.
        kernels.sort(key=lambda entry:(-len({p[2] for e in entry[0] for block in blocks_for(cell.sitegroups,e) for p in block}),entry))
        kernels=kernels[:limit]
    def sym_sum(pair):
        a,b=pair
        m=ops[a]@ops[b]
        return (m+m.T)*.5
    for first,second in kernels:
        diff=(sym_sum(first)-sym_sum(second)).tocsr()
        diff.eliminate_zeros()
        if diff.nnz:
            cell.add(['jordan',*[list(v) for v in first+second]],'gauge',diff)
    return len(kernels)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('shape')
    p.add_argument('seed',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--mode',choices=['edges','neighbors'],default='neighbors')
    p.add_argument('--steps',type=int,default=90)
    p.add_argument('--target',type=float,default=.602)
    p.add_argument('--limit',type=int,default=45)
    args=p.parse_args();enable()
    d=json.loads(args.seed.read_text())
    points,extra=shapes()[args.shape]
    c=extend(Mixed(points,extra),2);add_conditionals(c)
    transfers(c); count=add_quadratic(c,args.mode,args.limit)
    print('coordinates',len(c.names),'new Jordan',count,'physical',c.physical,flush=True)
    result=fast_search.optimize(c,d,args.steps,args.out.with_suffix('.log'),args.target)
    args.out.write_text(json.dumps(result)+'\n')
    print('coupling bracket',result['lower'],result['upper'],flush=True)
