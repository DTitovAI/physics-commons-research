"""Finite path and usage diagnostics for I-III, using integer counts."""
import json
from collections import Counter

def stages(u,v,s):
    k=1
    while k<s:
        for i in range(2*k):
            if i==u%k and u&k:
                for _ in range(k):
                    yield k,1
            if i==k+v%k and v&k:
                for _ in range(k):
                    yield k,2
            yield k,0
        k*=2

def run(s,h,K):
    ell=2*(s-1)
    m=5*s+3
    count=Counter()
    origins={}
    middle=m-2*ell
    for u in range(s):
        for v in range(h):
            start=list(stages(u,v,s))
            word=[(k,a,1) for k,a in start]+[(0,0,1)]*middle
            word.extend((-k,a,1 if a==0 else -1) for k,a in reversed(start))
            assert len(word)==m+2*u+2*v
            z=[0]*3
            seen=set()
            prefix=[]
            for k,a,d in word:
                z[a]+=min(0,d)
                edge=(*z,a)
                assert edge not in seen
                seen.add(edge)
                if k and abs(k)<K:
                    prefix.append((edge,d))
                count[k,edge]+=1
                z[a]+=max(0,d)
            assert z==[m,0,0]
            assert tuple(prefix)==origins.setdefault((u%K,v%K),tuple(prefix))
    costs=Counter()
    for (k,e),n in count.items():
        if not k:
            assert n==1
        else:
            assert n*abs(k)*min(h,abs(k))<=s*h
        costs[k]+=n*n
    assert costs[0]==middle*s*h
    for k in costs:
        if k:
            assert costs[k]*min(h,abs(k))<=4*(s*h)**2
    return dict(widths=[s,h],length=m,paths=s*h,edges=len(count),
                sum_squared_counts=sum(costs.values()),normalizer=(s*h)**2,
                fixed_residue_classes=len(origins))

print(json.dumps([run(*p) for p in [(1,1,1),(8,8,4),(32,1,1),
                                      (32,8,4),(64,16,8),(128,32,8)]]))
