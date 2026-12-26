"""Exact finite geometry tests. All coordinates here are doubled."""
from fractions import Fraction as F
from collections import defaultdict

def det(p,q,r):
    return (q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0])


def test(k):
    L = 8 << k
    m = L//2-2
    tiles = {}
    def add(label,poly):
        assert label not in tiles
        v = [det(poly[i-2],poly[i-1],p) for i,p in enumerate(poly)]
        assert all(t>0 for t in v) or all(t<0 for t in v)
        tiles[label] = poly

    # One interval between center lines, including the two bordering hubs.
    for j,(x,s) in enumerate([(0,1),(2*L,-1)]):
        add(('hub',j),[(x-2,-2),(x+2,-2),(x+2,2),(x-2,2)])
        add(('wing',j),[(x+u*s,v) for u,v in [(2,-2),(4,-2),(5,0),(4,2),(2,2)]])
    for s in (1,-1):
        for x in range(0,2*L+1,4):
            add(('belt',x,s),[(x-2,2*s),(x+2,2*s),(x+2,4*s),(x-2,4*s)])
        for i in range(m):
            x = 4+4*i
            add(('rail',i,s),[(x+(i==0),0),(x+4-(i==m-1),0),(x+4,s*2),(x,s*2)])
    edges = defaultdict(list)
    area2 = 0
    for z,p in tiles.items():
        area2 += abs(sum(det((0,0),a,b) for a,b in zip(p[-1:]+p[:-1],p)))
        for a,b in zip(p[-1:]+p[:-1],p):
            edges[tuple(sorted((a,b)))].append(z)
    assert area2 == 2*(2*L+4)*8
    G = {j:set() for j in tiles}
    for e,adj in edges.items():
        if len(adj)==2:
            a,b = adj
            G[a].add(b)
            G[b].add(a)
        else:
            assert len(adj)==1
    seen=set()
    stack=[('hub',0)]
    while stack:
        a=stack.pop()
        if a not in seen:
            seen.add(a)
            stack.extend(G[a]-seen)
    assert len(seen)==len(G)
    # L U = U tridiag(-1,4,-1), column by column.
    for i in range(m):
        u={('rail',i,1):1,('rail',i,-1):-1}
        target={t for v in u for t in G[v]}|set(u)
        target.update(('rail',j,s) for j in (i-1,i+1) if 0<=j<m for s in (1,-1))
        for a in target:
            val=len(G[a])*u.get(a,0)-sum(u.get(b,0) for b in G[a])
            ref=0
            if a[0]=='rail':
                _,j,s=a
                ref=s*(4*(j==i)-(abs(j-i)==1))
            assert val==ref
    # Non-incidences along the outer seams. Adding all positive contacts
    # would give the first upper rail an extra edge to the belt at x=4.
    for i in range(m):
        x=4+4*i
        for b in (x,x+4):
            assert min(x+4,b+2)-max(x,b-2)==2
            assert ('belt',b,1) not in G['rail',i,1]
    assert ('rail',0,1) not in G['belt',4,1]
    per_tile = F(1,2**(k+1)*L)/F(17,12)
    assert per_tile==F(3,68*4**k)
    print("k",k,"length",L,"columns",m,"weight per eigenvalue >=",per_tile)


def mark(i,j):
    a,b=3*i+1,3*j+1
    return (a&-a)>=(b&-b)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for k in range(9):
        test(k)
    for d in range(1,9):
        R=1<<d
        for j in range(R):
            b=3*j+1
            if b%R==0:
                continue
            assert sum(mark(i,j) for i in range(R))==R//(b&-b)
    assert F(3,68)*(4*2-2*F(4,3))==F(4,17)
    print("row periods and odd-mode total lower bound 4/17 checked")
