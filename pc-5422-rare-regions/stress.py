"""Construct and test the shell surgery on a finite periodic bipartite network.
The initial example illustrates combinatorics only. It need not have a Maxwell gap.
"""
from itertools import product
from collections import deque
from math import dist,sin,cos,pi

def test(m,s):
    R=m*s
    L=4*R+2*s
    A=range(-L//2,L//2)
    coords=[]
    old=[]
    def index(v):
        i,j,k=[(a+L//2)%L for a in v]
        return 2*((i*L+j)*L+k)
    links=[(0,0,0),(-1,0,0),(0,-1,0),(0,0,-1)]
    for v in product(A,repeat=3):
        a=index(v)
        assert a==len(coords)
        for off in (0.2,0.45):
            coords.append(tuple(x+off for x in v))
        old.extend((a,index(tuple(x+y for x,y in zip(v,d)))+1) for d in links)
    cells={v:[] for v in product(range(-2*m,2*m),repeat=3)
           if not all(-m<=x<m for x in v)}
    assert len(cells)==56*m**3
    def cell(t): return tuple(int(x//s) for x in coords[t])
    inside={i for i,v in enumerate(coords) if max(map(abs,v))<2*R}
    stubs={v:[] for v in cells}
    kept=[]
    for a,b in old:
        if a in inside and b in inside: continue
        if a in inside or b in inside:
            if b in inside:a,b=b,a
            stubs[cell(a)].append(b)
        else:kept.append((a,b))
    keys=sorted(cells)
    for j,t in enumerate(sorted(inside)):cells[keys[j%len(keys)]].append(t)
    parent={keys[0]:None}
    order=[keys[0]]
    for v in order:
        for i,d in product(range(3),(-1,1)):
            t=list(v)
            t[i]+=d
            u=tuple(t)
            if u in cells and u not in parent:parent[u]=v;order.append(u)
    assert set(order)==set(cells)
    p={v:len(stubs[v]) for v in cells}
    connections=[]
    for v in order[:0:-1]:
        u=parent[v]
        n=2+p[v]%2
        p[v]+=n
        p[u]+=n
        connections.extend([(u,v)]*n)
    assert all(q%2==0 for q in p.values())
    free={}
    added=[]
    new=coords.copy()
    for v,vs in cells.items():
        k=len(vs)
        assert k>=2*p[v]+5
        q=1
        while q**3<k:q+=1
        for j,t in enumerate(vs):
            new[t]=tuple(s*(x+(y+0.5)/q) for x,y in zip(v,(j//(q*q),j//q%q,j%q)))
            added.append((t,vs[(j+1)%k]))
        free[v]=[]
        # Maximal greedy matching in the chord graph, stopped at required size.
        for j,t in enumerate(vs):
            u=vs[(j+2)%k]
            if len(free[v])<p[v] and t not in free[v] and u not in free[v]:
                free[v].extend([t,u])
            else:added.append((t,u))
        assert len(free[v])==p[v]
        for a in stubs[v]:added.append((free[v].pop(),a))
    for u,v in connections:added.append((free[u].pop(),free[v].pop()))
    assert not any(free.values()) and len(set(new))==len(coords)
    adj=[set() for _ in new]
    for a,b in kept+added:
        assert a!=b and b not in adj[a]
        adj[a].add(b)
        adj[b].add(a)
        # Agree on at least one outside half-space under the nearest periodic lift.
        x=new[a]
        y=tuple(t-L*round((t-z)/L) for t,z in zip(new[b],x))
        assert dist(x,y)<4*s
        assert any(min(t,z)>=R or max(t,z)<=-R for t,z in zip(x,y))
    assert all(len(t)==4 for t in adj)
    seen={0}
    queue=deque(seen)
    while queue:
        for b in adj[queue.popleft()]:
            if b not in seen:seen.add(b);queue.append(b)
    assert len(seen)==len(coords)
    for kvec in [(1,0,0),(0,1,0),(0,0,1),(1,-2,1)]:
        def amplitude(points):
            return sum(complex(cos(t),sin(t)) for t in
                       (2*pi*sum(k*x for k,x in zip(kvec,v))/L for v in points))
        assert abs(amplitude(coords))<1e-6
        assert abs(amplitude(new))<=2*len(inside)
    print('shell',m,s,'vertices',len(new),'edges',len(added)+len(kept),
          'changed cube population',len(inside),'all degree 4, simple, connected, empty inner cube')
for m in [1,2]:test(m,4)
