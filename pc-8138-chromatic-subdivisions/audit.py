"""Independent checks via colour partitions, without contraction or deletion."""
from itertools import combinations
from math import comb
from functools import lru_cache

def parts(n,p=(0,)):
    if len(p)==n:
        yield p
        return
    for v in range(max(p)+2):
        yield from parts(n,p+(v,))

def supports(edges,d,i=0,chosen=()):
    if i==len(edges):
        if min(d)>=2:
            yield chosen
        return
    x,y=edges[i]
    for m in range(5-max(d[x],d[y])):
        if y==len(d)-1 and d[x]+m<2:continue
        d[x]+=m
        d[y]+=m
        yield from supports(edges,d,i+1,chosen+(m,))
        d[x]-=m
        d[y]-=m

def no_bridges(n,E):
    for k in range(1,1<<(n-1)):
        if sum(1 for x,y in E if ((k>>x)^(k>>y))&1)<2:return False
    return True

@lru_cache(None)
def falling(k):
    # (r+1)_k in increasing powers of r
    a=[1]
    for j in range(k):
        a=[(1-j)*x+y for x,y in zip(a+[0],[0]+a)]
    return a

def audit_flow(n,m,part):
    size=sum(m)
    c=size+1-n
    f=[0]*(n+c+1)
    for classes,inside in part:
        equal=sum(m[k] for k in inside)
        sign=(-1)**(size-equal)
        for j,x in enumerate(falling(classes)):f[equal+j]+=sign*x
    # Remove q^n exactly to recover F_A(r+1) from the centred colour sum.
    for _ in range(n):
        for i in range(1,len(f)):f[i]-=f[i-1]
        assert f.pop()==0
    assert len(f)==c+1 and f[0]==0 and f[c]==1
    for j in range(c):
        assert 0<=(-1)**j*f[c-j]<=comb(n-2+j,j)

def audit_discovery(n,E,root):
    # All closed edges can be skipped when reconstructing the open discovery order.
    adj=[[] for _ in range(n)]
    for i,(x,y) in enumerate(E):
        adj[x].append((i,y))
        adj[y].append((i,x))
    exposed={i for i,_ in adj[root]}
    seen={root}
    k=len(exposed)
    def enter(x):
        seen.add(x)
        tested=0
        old=sum(i in exposed for i,_ in adj[x])
        assert old>=1
        if old==1:
            assert 1<=len(adj[x])-old<=3
            tested=1
        for i,y in adj[x]:
            if i in exposed:continue
            exposed.add(i)
            if y not in seen:tested+=enter(y)
        return tested
    tests=0
    for _,y in adj[root]:
        if y not in seen:tests+=enter(y)
    assert len(seen)==n and tests>=max(0,n-k)

for n in range(2,6):
    edges=list(combinations(range(n),2))
    part=[(1+max(p),[i for i,(x,y) in enumerate(edges) if p[x]==p[y]]) for p in parts(n)]
    good=0
    for m in supports(edges,[0]*n):
        E=[e for e,k in zip(edges,m) for _ in range(k)]
        if not no_bridges(n,E):continue
        audit_flow(n,m,part)
        for root in range(n):
            audit_discovery(n,E,root)
            audit_discovery(n,E[::-1],root)
        good+=1
    print("vertices",n,"labelled connected bridgeless supports",good,"root/order checks",2*n*good)
