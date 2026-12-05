"""Symmetry differences of products of bonds or of bonds with two occupations."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations

from scipy import sparse

import quadratic


def add_products(cell, limit):
    matrices = {tuple(op[1:]): m for op,m in zip(cell.names,cell.parts) if op[0] in ('p','v','w')}
    for i,j in combinations(range(cell.n),2):
        if sum(abs(a-b) for a,b in zip(cell.points[i],cell.points[j]))==1 and (i,j,2) not in matrices and (j,i,2) not in matrices:
            matrices[i,j,2]=cell.exchange(i,j,2,2)
    orbits=defaultdict(list)
    for a,b in combinations(matrices,2):
        if len(set(a[:2]+b[:2]))==4:
            orbits[quadratic.pair_signature(cell.sitegroups,a,b)].append((a,b))
    pairs=[(n,items[0]) for items in orbits.values() for n in items[1:]]
    def rank(pair):
        first=pair[0]
        layers={s[2] for v in first for group in quadratic.blocks_for(cell.sitegroups,v) for s in group}
        return -len(layers),pair
    for a,b in sorted(pairs,key=rank)[:limit]:
        # Operators on disjoint groups commute.
        op=matrices[a[0]] @ matrices[a[1]]-matrices[b[0]] @ matrices[b[1]]
        op.eliminate_zeros()
        if op.nnz:
            cell.add(['jordan',*[list(v) for v in a+b]],'gauge',op)

    @lru_cache(None)
    def sig(i,j,edge):
        terms=[]
        for sym in quadratic.group():
            blocks=[tuple(sorted(quadratic.transform(s,sym) for s in g)) for g in
                    [cell.sitegroups[i],cell.sitegroups[j],*quadratic.blocks_for(cell.sitegroups,edge)]]
            origin=tuple(t-t%2 for t in min(s for block in blocks for s in block))
            a,b,u,v=[tuple(tuple(t-x for t,x in zip(s,origin)) for s in block) for block in blocks]
            terms.append((tuple(sorted((a,b))),tuple(sorted((u,v)))))
        return min(terms)
    data=defaultdict(list)
    for e in matrices:
        for i,j in combinations(range(cell.n),2):
            if i not in e[:2] and j not in e[:2]:
                data[sig(i,j,e)].append((i,j,*e))
    terms=[(x,items[0]) for items in data.values() for x in items[1:]]
    def rank2(ab):
        i,j,*e=ab[0]
        layers={s[2] for g in [cell.sitegroups[i],cell.sitegroups[j],*quadratic.blocks_for(cell.sitegroups,e)] for s in g}
        return -len(layers),ab
    def marker(spec):
        i,j,*v=spec
        return matrices[tuple(v)].multiply((cell.qs[i]&cell.qs[j])[:,None]).tocsr()
    used=0
    for a,b in sorted(terms,key=rank2)[:limit]:
        op=marker(a)-marker(b)
        op.eliminate_zeros()
        if op.nnz:
            cell.add(['markers',list(a),list(b)],'gauge',op);used+=1
    return min(limit,len(pairs)),used
