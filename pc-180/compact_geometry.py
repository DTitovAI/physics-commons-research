"""Look for a compact connected geometry in a single real oriented affine patch.

Forbidden adjacent swaps force equality of binary chamber variables. The
Kleiss-Kuijf shuffle equations enforce the nonplanar form exactly. Disconnected
integer solutions generate globally valid vertex-separator inequalities.
"""
import argparse,json,time
from collections import Counter,defaultdict
from itertools import permutations
from pathlib import Path
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csr_matrix,vstack
from connect import poles,triples,labels,cyc


def shuffles(l,r):
    if not l or not r:
        yield l+r
    else:
        for v in shuffles(l[1:],r):yield l[:1]+v
        for v in shuffles(l,r[1:]):yield r[:1]+v


def coordinates(t):
    pivot=t.index(7)
    l,r=t[:pivot],t[pivot+1:][::-1]
    return {s:(-1)**len(r) for s in shuffles(l,r)}


def blocks():
    perms=list(permutations(labels[1:]))
    nbr={};bad={}
    for t in perms:
        pairs=[]
        for j in range(5):
            v=list(t);v[j],v[j+1]=v[j+1],v[j]
            pairs.append((tuple(v),tuple(sorted(t[j:j+2]))))
        nbr[t]=[v for v,_ in pairs]
        bad[t]=[v for v,p in pairs if p not in poles]
    remaining=set(perms);groups=[]
    while remaining:
        frontier=[min(remaining)];remaining.remove(frontier[0]);bundle=[]
        while frontier:
            t=frontier.pop();bundle.append(t)
            for v in bad[t]:
                if v in remaining:
                    remaining.remove(v);frontier.append(v)
        groups.append(sorted(bundle))
    which={t:i for i,g in enumerate(groups) for t in g}
    graph=[{which[v] for t in g for v in nbr[t]}-{i} for i,g in enumerate(groups)]
    return groups,graph


def components(active,graph):
    unvisited=set(active);result=[]
    while unvisited:
        first=unvisited.pop();stack=[first];comp={first}
        while stack:
            for k in graph[stack.pop()]&unvisited:
                unvisited.remove(k);comp.add(k);stack.append(k)
        result.append(comp)
    return result


def construct():
    groups,graph=blocks()
    coords={t:i for i,t in enumerate(permutations(range(2,7)))}
    M=np.zeros((120,len(groups)),dtype=int)
    target=np.zeros(120,dtype=int)
    for j,g in enumerate(groups):
        for t in g:
            pos={v:i for i,v in enumerate((1,)+t)}
            base=all(not ((pos[i]>pos[k])^(pos[i]>pos[l])^(pos[k]>pos[l])) for i,k,l in triples)
            for s,v in coordinates(t).items():
                M[coords[s],j]+=v
                if base:target[coords[s]]+=v
    return groups,graph,M,target


def solve(sign,limit,out,hint=None,cutoff=None):
    groups,graph,M,target=construct()
    from bridge import patch_fibres,connect_patch
    paths=patch_fibres(groups)
    best=100
    n=len(groups);cost=np.array([len(g) for g in groups])
    print('classes',n,'edges',sum(map(len,graph))//2,flush=True)
    A=csr_matrix(M);lo=list(sign*target);hi=lo.copy()
    if cutoff is not None:
        A=vstack([A,csr_matrix(cost)]).tocsr()
        lo.append(-np.inf);hi.append(cutoff)
    already=set()
    start=time.perf_counter()
    roundno=0
    while (left:=limit-(time.perf_counter()-start))>0:
        roundno+=1
        result=milp(cost,integrality=np.ones(n),bounds=Bounds(0,1),
                    constraints=LinearConstraint(A,np.array(lo),np.array(hi)),
                    options={'time_limit':left,'mip_rel_gap':0})
        if result.x is None:
            print(result.message,flush=True);return
        active={int(k) for k in np.where(result.x>.5)[0]}
        assert np.array_equal(M@np.round(result.x),sign*target)
        cc=components(active,graph);length=int(sum(cost[k] for k in active))
        print(roundno,'chambers',length,'components',len(cc),'bound',result.mip_dual_bound,flush=True)
        if len(cc)>1 and length+6<best:
            path=connect_patch(frozenset(active),graph,paths,min(3,(best-length-1)//6))
            if path is not None:
                new,route=path
                best=sum(len(groups[k]) for k in new)
                rows=[list((1,)+t if -sign==1 else ((1,)+t)[::-1])
                      for k in sorted(new) for t in groups[k]]
                (out/'submission').mkdir(parents=True,exist_ok=True)
                (out/'submission/chambers.json').write_text(json.dumps({'chambers':rows},separators=(',',':'))+'\n')
                (out/'patch-certificate.json').write_text(json.dumps(dict(sign=sign,
                    active_classes=sorted(new),base_classes=sorted(active),added_paths=route,
                    chambers=best),indent=2)+'\n')
                print('connected trial',best,flush=True)
        if len(cc)==1:
            # The original positive-winding reference evaluates to -F.
            overall=-sign
            rows=[list((1,)+t if overall==1 else ((1,)+t)[::-1])
                  for k in sorted(active) for t in groups[k]]
            (out/'submission').mkdir(parents=True,exist_ok=True)
            (out/'submission/chambers.json').write_text(json.dumps({'chambers':rows},separators=(',',':'))+'\n')
            (out/'patch-certificate.json').write_text(json.dumps(dict(
                sign=sign,active_classes=sorted(active),chambers=length,solver_status=result.message,
                dual_bound=result.mip_dual_bound,rounds=roundno),indent=2)+'\n')
            return
        rows=[]
        for c in cc:
            rim=set.union(*(graph[k] for k in c))-c
            for other in cc:
                if other is c:continue
                # Necessary for any connected witness using one vertex on each side.
                for i in c:
                    for j in other:
                        key=tuple(sorted(rim)),min(i,j),max(i,j)
                        if key in already:continue
                        already.add(key)
                        row={k:-1 for k in rim};row[i]=row.get(i,0)+1;row[j]=row.get(j,0)+1
                        rows.append(row)
        if not rows:raise RuntimeError('no separating inequality')
        rr=[];ccs=[];vals=[]
        for j,row in enumerate(rows):
            for k,v in row.items():rr.append(j);ccs.append(k);vals.append(v)
        A=vstack([A,csr_matrix((vals,(rr,ccs)),shape=(len(rows),n))]).tocsr()
        lo.extend([-np.inf]*len(rows));hi.extend([1]*len(rows))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--sign',type=int,default=1,choices=(-1,1))
    ap.add_argument('--seconds',type=float,default=180)
    ap.add_argument('--cutoff',type=int)
    ap.add_argument('--out',type=Path,required=True)
    opts=ap.parse_args()
    solve(opts.sign,opts.seconds,opts.out,cutoff=opts.cutoff)
