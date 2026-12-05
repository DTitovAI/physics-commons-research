"""Independently enumerate dimers of line graphs; compare component counts with the theorems."""
from functools import lru_cache
from itertools import combinations
from collections import Counter
import json


def rank(words):
    pivots={}
    for x in words:
        while x:
            k=x.bit_length()-1
            if k not in pivots:
                pivots[k]=x
                break
            x^=pivots[k]
    return len(pivots)


def cycle_masks(adj):
    all_cycles=set()
    for start in range(len(adj)):
        def search(v,seen,edges):
            for w,j in adj[v]:
                if w==start and edges.bit_count()>=2:
                    all_cycles.add(edges|(1<<j))
                elif w>start and w not in seen:
                    search(w,seen|{w},edges|(1<<j))
        search(start,{start},0)
    return all_cycles


def direct_components(H):
    m=len(H)
    @lru_cache(None)
    def match(free):
        if not free:return ((),)
        i=(free&-free).bit_length()-1
        return tuple(((i,j),)+tail for j in range(i+1,m) if (free>>j)&1 and set(H[i])&set(H[j])
                     for tail in match(free^(1<<i)^(1<<j)))
    states=match((1<<m)-1)
    pairs=[]
    for a,S in enumerate(states):
        for b in range(a):
            diff=set(S)^set(states[b])
            incident={}
            for i,j in diff:
                incident.setdefault(i,[]).append(j)
                incident.setdefault(j,[]).append(i)
            start=next(iter(incident));seen={start};todo=[start]
            while todo:
                for v in incident[todo.pop()]:
                    if v not in seen:todo.append(v);seen.add(v)
            if len(seen)==len(incident):
                pairs.append((len(diff),a,b))
    parent=list(range(len(states)))
    def root(x):
        while x!=parent[x]:
            parent[x]=parent[parent[x]];x=parent[x]
        return x
    pairs.sort();count=len(states);out={};ptr=0
    for k in range(4,max(4,m)+1):
        while ptr<len(pairs) and pairs[ptr][0]<=k:
            _,a,b=pairs[ptr];ptr+=1
            i,j=root(a),root(b)
            if i!=j:parent[i]=j;count-=1
        out[k]=count
    return len(states),out


def inspect(H):
    n=max(max(edge) for edge in H)+1
    adj=[[] for _ in range(n)]
    for j,(a,b) in enumerate(H):
        adj[a].append((b,j));adj[b].append((a,j))
    def reach(s,excluded):
        seen={s};stack=[s];used=0
        while stack:
            for u,e in adj[stack.pop()]:
                if excluded>>e&1:continue
                used|=1<<e
                if u not in seen:stack.append(u);seen.add(u)
        return seen,used
    if len(reach(0,0)[0])<n:return None
    loops=cycle_masks(adj);betti=len(H)-n+1
    assert rank(loops)==betti
    cactus=all(not a&b for a,b in combinations(loops,2))
    costs=[]
    if cactus:
        for c in loops:
            verts={v for i,edge in enumerate(H) if (c>>i)&1 for v in edge}
            costs.append(c.bit_count()+sum(reach(v,c)[1].bit_count()%2 for v in verts))
    matched,counts=direct_components(H)
    for k,count in counts.items():
        lower=2**(betti-rank(c for c in loops if c.bit_count()<=k))
        upper=2**(betti-rank(c for c in loops if 2*c.bit_count()<=k))
        assert lower<=count<=upper
        if cactus:assert count==2**sum(t>k for t in costs)
    return cactus,matched,len(counts)


def verify():
    counts=Counter()
    for n in range(2,6):
        edges=list(combinations(range(n),2))
        for size in range(2,len(edges)+1,2):
            for H in combinations(edges,size):
                if set(range(n))!={v for e in H for v in e}:continue
                data=inspect(H)
                if data is None:continue
                cactus,m,ks=data
                counts['labeled_connected_graphs']+=1
                counts['cacti']+=int(cactus)
                counts['line_graph_matchings']+=m
                counts['threshold_checks']+=ks
    extra=[]
    for r in range(3,10):
        H=[(i,(i+1)%r) for i in range(r)]+[(i,r+i) for i in range(r)]
        m,cs=direct_components(H)
        assert m==2 and cs[2*r]==1 and cs[2*r-1]==2
        extra.append([r,2*r])
    # Multiple cyclic blocks and a high-degree articulation for fiber flips.
    examples=[[(0,1),(1,2),(2,0),(0,3),(3,4),(4,0)],
              [(0,1),(1,2),(2,0),(0,3),(3,4),(4,0),(0,5),(5,6)],
              [(0,1),(1,2),(2,3),(3,0),(3,4),(4,5),(5,6),(6,3),(4,7),(0,8)]]
    for H in examples:
        assert inspect(H)[0]
    return {**counts,'sunlet_cycle_length_and_exact_threshold':extra,'additional_multicycle_cacti':len(examples)}

if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
