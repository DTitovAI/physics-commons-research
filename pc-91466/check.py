"""Exact finite diagnostics of path selection, wiring and localization. Python 3.9+."""
from fractions import Fraction as Q
from collections import deque
from functools import lru_cache

if not __debug__:
    raise RuntimeError("enable assertions")
edges=[(0,1),(0,2),(1,2),(1,3),(2,4),(3,4),(3,5),(4,6),(5,6),(5,7),(6,7)]
bits={tuple(sorted(e)):1<<i for i,e in enumerate(edges)}
def bit(x,y):
    return bits[min(x,y),max(x,y)]
nodes=frozenset(range(8))
def search(mask,heads):
    path={x:(x,) for x in sorted(heads)}
    nbr=[[] for x in nodes]
    for i,(a,b) in enumerate(edges):
        if mask>>i&1:
            nbr[a].append(b)
            nbr[b].append(a)
    todo=deque(path)
    while todo:
        a=todo.popleft()
        for b in sorted(nbr[a]):
            if b not in path:
                path[b]=path[a]+(b,)
                todo.append(b)
    return path
@lru_cache(None)
def conduct(mask,ground):
    # Short the target and eliminate interior nodes by Schur complementation.
    assert 0 not in ground
    Y=[[Q(0)]*9 for _ in range(9)]
    for i,(a,b) in enumerate(edges):
        if not(mask>>i&1):
            continue
        a=8 if a in ground else a
        b=8 if b in ground else b
        if a!=b:
            Y[a][b]+=1
            Y[b][a]+=1
    live=[*range(9)]
    for v in range(1,8):
        live.remove(v)
        N=[j for j in live if Y[v][j]]
        d=sum(Y[v][j] for j in N)
        for i,a in enumerate(N):
            for b in N[:i]:
                Y[b][a]+=Y[a][v]*Y[v][b]/d
                Y[a][b]=Y[b][a]
    return Y[0][8]

def prefix(mask,path,m):
    for e in zip(path,path[1:]):
        mask &= ~bit(*e)
    return frozenset(search(mask,path[:m]))
count=overlap=mono=local=bad=0
for mask in range(1<<len(edges)):
    paths=search(mask,[0])
    if 7 not in paths:
        continue
    path=paths[7]
    for m in (2,3):
        count+=1
        tail=frozenset(path[m:])
        U=prefix(mask,path,m)
        if U&tail:
            overlap+=1
        sphere=frozenset(x for x in paths if len(paths[x])==m+1)
        assert set(search(mask,path[:1]))>=U
        assert conduct(mask,nodes-U)<=conduct(mask,tail)<=conduct(mask,sphere)
        for v in nodes-U:
            assert conduct(mask,frozenset([v]))<=conduct(mask,nodes-U)
        for i,(a,b) in enumerate(edges):
            if (mask>>i)&1 and ((a in U)!=(b in U)):
                assert (b if a in U else a) in tail
        for L in range(1,len(path)):
            B=frozenset(x for x in paths if len(paths[x])<=L)
            assert conduct(mask,nodes-(U&B))<=conduct(mask,nodes-U)+conduct(mask,nodes-B)
            local+=1
        # Once selected, deleting an unused edge must preserve selection.
        pathmask=sum(bit(*e) for e in zip(path,path[1:]))
        for i,_ in enumerate(edges):
            if mask & ~pathmask & (1<<i):
                sub=mask^(1<<i)
                p2=search(sub,[0])
                assert p2[7]==path
                assert prefix(sub,path,m)<=U
                assert conduct(sub,tail)<=conduct(mask,tail)
                smaller_sphere=frozenset(x for x in p2 if len(p2[x])==m+1)
                bad+=conduct(sub,smaller_sphere)>conduct(mask,sphere)
                mono+=1
assert count and overlap and local and mono
print("Bond subsets",1<<len(edges))
print("Path cuts",count,"with prefix-tail overlap",overlap)
print("Conductance union tests",local)
print("Unused-edge deletion tests",mono)
print("Failures for the alternative moving intrinsic target",bad)
