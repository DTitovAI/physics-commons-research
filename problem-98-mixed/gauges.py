"""General orbit-cancelling two-spin exchanges, including nonadjacent spins."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,product
import numpy as np
from scipy import sparse
from sympy import Matrix
from certificate import group,transform
from mixed_cells import endpoints


@lru_cache(None)
def pair_orbit(a,b):
    images=[]
    for sym in group():
        s,t=sorted((transform(a,sym),transform(b,sym)))
        origin=tuple(x-x%2 for x in s)
        images.append(tuple(tuple(x-y for x,y in zip(p,origin)) for p in (s,t)))
    return min(images)


def extend(cell,radius=3,activate_all=False):
    active={d[2] for d in cell.names if d[0]=='p' and d[3] in (0,1)}
    desc=[];signatures=[]
    def atom(name,i,j,k):
        first=cell.sitegroups[i];second=cell.sitegroups[j]
        if k==4:
            terms=[(second[0],1),(second[1],-1)]
        else:
            terms=[(s,1) for s in second]
        sig=Counter()
        for a,(b,sign) in product(first,terms):
            sig[pair_orbit(a,b)]+=sign
        desc.append([name,i,j,k]);signatures.append(sig)
    for i,j in combinations(range(cell.n),2):
        if sum(abs(a-b) for a,b in zip(cell.points[i],cell.points[j]))>radius:
            continue
        atom('x',i,j,2)
        for source,target in ((i,j),(j,i)):
            if target in active or activate_all:
                atom('x',source,target,4)
    for i in range(cell.n):
        for j in range(cell.n,len(cell.sitegroups)):
            sx,sy,sz=cell.sitegroups[j][0]
            cx,cy,cz=endpoints(cell.points[i])[0]
            if max(abs(sx-cx),abs(sy-cy))+abs(sz-cz)<=radius+1:
                atom('x',i,j,3)
    keys=sorted({k for sig in signatures for k,v in sig.items() if v})
    matrix=Matrix([[sig[key] for sig in signatures] for key in keys])
    kernel=matrix.nullspace()
    ops={}
    def get(k):
        if k not in ops:
            _,i,j,t=desc[k]
            ops[k]=(cell.exchange(i,j,2,0)-cell.exchange(i,j,2,1)) if t==4 else cell.exchange(i,j,2,t)
        return ops[k]
    cell.active_dimers=set(range(cell.n)) if activate_all else active
    for col in kernel:
        entries=[(k,F(int(y.p),int(y.q))) for k,y in enumerate(col) if y]
        # Two-spin TT differences are already included in the basic overlap list.
        if all(desc[k][3]==2 for k,w in entries) and any(d[0]=='tt' for d in cell.names):
            continue
        values=sum((float(w)*get(k) for k,w in entries),sparse.csr_matrix((cell.dim,cell.dim)))
        if values.nnz:
            cell.add(['sum',[[str(w),desc[k]] for k,w in entries]],'gauge',values)
    return cell
