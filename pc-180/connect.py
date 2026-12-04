"""Connect a seven-point residue geometry by oriented forgetful-map fibres."""
from itertools import permutations,combinations,product
from collections import defaultdict,deque,Counter
from pathlib import Path
import json
import random
import argparse

labels=tuple(range(1,8))
pairs=list(combinations(labels,2))
idx={p:i for i,p in enumerate(pairs)}
mask=(1<<21)-1
triples=((1,2,3),(1,4,5),(1,6,7),(2,4,6),(3,5,7))
poles={p for f in triples for p in combinations(f,2)}
dest=Path(__file__).resolve().parent
cyc=lambda v:list(zip(v,v[1:]+v[:1]))


def key(v,ids):
    pos={abs(t):i for i,t in enumerate(v)}
    neg={-t for t in v if t<0}
    ps=list(combinations(ids,2))
    w=sum(1<<k for k,(i,j) in enumerate(ps) if (pos[i]>pos[j])^(i in neg)^(j in neg))
    return w^((1<<len(ps))-1) if w%2 else w


def generate():
    orders={}
    bygroup=defaultdict(dict)
    base={}
    for tail in permutations(labels[1:]):
        t=(1,)+tail
        pos={x:i for i,x in enumerate(t)}
        if all(not ((pos[i]>pos[j])^(pos[i]>pos[k])^(pos[j]>pos[k])) for i,j,k in triples):
            base[key(t,labels)]=t
        if t[1]>t[-1]:
            continue
        basetypes=[]
        for drop in labels:
            reduced=[i for i in t if i!=drop]
            if all(tuple(sorted((i,j))) in poles for i,j in cyc(reduced)):
                pivot=reduced.index(min(reduced))
                canonical=reduced[pivot:]+reduced[:pivot]
                basetypes.append((drop,tuple(i for i in labels if i!=drop),
                                  1 if canonical[1]<canonical[-1] else -1))
        for sg in product((1,-1),repeat=6):
            v=(1,)+tuple(x*s for x,s in zip(t[1:],sg))
            k=key(v,labels)
            orders[k]=v
            for drop,ids,winding in basetypes:
                w=tuple(i for i in v if abs(i)!=drop)
                bygroup[drop,key(w,ids)][k]=winding
    assert len(orders)==23040 and len(base)==24
    def direction(v):
        v=tuple(abs(e) for e in v);j=v.index(1)
        return 1 if v[(j+1)%7]<v[(j-1)%7] else -1
    support={k:direction(v) for k,v in base.items()}
    # Directed cancellation follows from the actual residue on each facet.
    sides={}
    for k,v in orders.items():
        t=tuple(abs(x) for x in v)
        edges={}
        for i,j in cyc(t):
            pj=tuple(sorted((i,j)))
            reduced=tuple(x for x in t if x!=pj[1])
            flips=sum(a>b for a,b in cyc(reduced))+(i>j)
            edges[pj]=(-1)**flips
        sides[k]=edges
    nbr={}
    for k,ed in sides.items():
        nn=[]
        for pair,s in ed.items():
            w=k^(1<<idx[pair])
            if w%2:
                w^=mask
            nn.append((w,-s*sides[w][pair]))
        nbr[k]=nn
    return orders,support,bygroup,nbr


def connected(support,nbr):
    remaining=set(support);blocks=[]
    while remaining:
        s={remaining.pop()};queue=list(s)
        while queue:
            k=queue.pop()
            for j,h in nbr[k]:
                if j in support:
                    assert support[j]==support[k]*h
                    if j in remaining:
                        remaining.remove(j);s.add(j);queue.append(j)
        blocks.append(s)
    return sorted(blocks,key=len)


def fibres(groups,nbr):
    f=[]
    for g,members in groups.items():
        assert len(members)==12
        if len(connected(members,nbr))!=1:
            raise AssertionError(g)
        rim={}
        for k,t in members.items():
            for j,h in nbr[k]:
                if j not in members:
                    if j in rim:
                        assert rim[j]==t*h
                    rim[j]=t*h
        f.append((g,members,rim))
    return f


def connect(support,f,nbr,rng,max_depth=5):
    front=defaultdict(list)
    for i,(_,members,_) in enumerate(f):
        for k in members:
            front[k].append(i)
    def fits(i,sign,existing):
        _,m,r=f[i]
        return m.keys().isdisjoint(existing) and all(existing[k]==sign*r[k] for k in r.keys()&existing.keys())
    def neighbors(rim,sign):
        seen=set()
        for k,t in rim.items():
            for i in front.get(k,()):
                new=(i,sign*t*f[i][1][k])
                if new not in seen:
                    seen.add(new);yield new
    choices=[]
    while True:
        blocks=connected(support,nbr)
        if len(blocks)==1:
            return choices
        block={k:i for i,b in enumerate(blocks) for k in b}
        # A fibre touching two components may close the gap in a single step.
        eligible={}
        anchor={}
        for i,(_,m,rim) in enumerate(f):
            for orient in (-1,1):
                if fits(i,orient,support):
                    eligible[i,orient]=True
                    touch=frozenset(block[k] for k in rim.keys()&support.keys())
                    if touch:
                        anchor[i,orient]=touch
        starts=list(anchor);rng.shuffle(starts)
        starts.sort(key=lambda v:-len(anchor[v]))
        best=None
        for targetlen in range(1,max_depth+1):
            if best:break
            for start in starts:
                i0,o0=start
                seen_state=set()
                def walk(route,occupied):
                    current=route[-1]
                    if anchor.get(current,frozenset())-anchor[start] or len(anchor[start])>1:
                        return route
                    if len(route)>=targetlen: return None
                    ne=list(neighbors(f[current[0]][2],current[1]))
                    rng.shuffle(ne);ne.sort(key=lambda v:0 if v in anchor else 1)
                    for v in ne:
                        if v not in eligible or v in route or (v,len(route)) in seen_state: continue
                        if not fits(*v,occupied): continue
                        seen_state.add((v,len(route)))
                        m=f[v[0]][1]
                        span=occupied|{k:t*v[1] for k,t in m.items()}
                        path=walk(route+[v],span)
                        if path:return path
                    return None
                best=walk([start],{k:t*o0 for k,t in f[i0][1].items()})
                if best:break
        if not best:
            return None
        for i,orient in best:
            g,m,_=f[i]
            assert fits(i,orient,support)
            support.update({k:t*orient for k,t in m.items()})
            choices.append([*g,orient])
        print('components',len(blocks),'add',len(best),'total',len(support),flush=True)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--seed',type=int,default=1);ap.add_argument('--attempts',type=int,default=1)
    ap.add_argument('--depth',type=int,default=4)
    ap.add_argument('--out',type=Path,default=dest)
    args=ap.parse_args()
    orders,base,groups,nbr=generate()
    f=fibres(groups,nbr)
    print('base components',list(map(len,connected(base,nbr))),'good fibres',len(f),flush=True)
    rng=random.Random(args.seed)
    for _ in range(args.attempts):
        support=base.copy()
        route=connect(support,f,nbr,rng,args.depth)
        if route is None:continue
        print('connected',len(support),'added fibres',len(route),flush=True)
        out=args.out; (out/'submission').mkdir(parents=True,exist_ok=True)
        # Pick the algebraic overall orientation by evaluating at one generic chart point.
        from fractions import Fraction
        from math import prod
        v={i:(-2,0,1,4,9,17,31)[i-1] for i in labels}
        def minor(i,j):return v[j]-v[i]
        F=Fraction((minor(1,4)*minor(1,7)*minor(2,6)*minor(3,5)-minor(1,5)*minor(1,6)*minor(2,4)*minor(3,7))**2,
                   prod(minor(i,j) for i,j in poles))
        pts={k:tuple(abs(z) for z in orders[k]) for k in support}
        actual=sum(Fraction(t,prod(minor(i,j) for i,j in cyc(pts[k]))) for k,t in support.items())
        assert F!=0 and abs(actual)==abs(F)
        overall=int(F/actual)
        rows=[list(orders[k] if t*overall==1 else orders[k][::-1]) for k,t in sorted(support.items())]
        (out/'submission/chambers.json').write_text(json.dumps({'chambers':rows},separators=(',',':'))+'\n')
        (out/'fibre-certificate.json').write_text(json.dumps({'overall':overall,'fibres':route},indent=2)+'\n')
        return
    raise SystemExit('no path with the selected search parameters')


if __name__=='__main__':
    main()
