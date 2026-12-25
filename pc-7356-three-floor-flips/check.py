"""Independent finite flip graphs and a boundary-offset test. Standard Python 3."""
from collections import deque
from itertools import product
import sys

def graph(L, M):
    size=L*M*3
    def cell(x,y,z):
        return (z*M+y)*L+x
    def cuboid(a,b,c,r,s,t):
        return sum(1<<cell(x,y,z) for x,y,z in product(range(a,a+r),range(b,b+s),range(c,c+t)))
    through=[[] for _ in range(size)]
    for r,s,t in [(1,2,2),(2,1,2),(2,2,1)]:
        for a,b,c in product(range(L-r+1),range(M-s+1),range(4-t)):
            tile=cuboid(a,b,c,r,s,t)
            through[cell(a,b,c)].append(tile)
    def generate(empty,tiles):
        if not empty:
            yield frozenset(tiles)
            return
        i=(empty&-empty).bit_length()-1
        for tile in through[i]:
            if empty&tile==tile:
                yield from generate(empty^tile,tiles+[tile])
    states=set(generate((1<<size)-1,[]))
    if not states:
        assert L%2 or M%2
        print('%dx%dx3 no tiling'%(L,M))
        return
    assert L%2==M%2==0
    cubes=[]
    for a,b,c in product(range(L-1),range(M-1),range(2)):
        masks=cuboid(a,b,c,2,2,2)
        choices=[]
        for r,s,t in [(1,2,2),(2,1,2),(2,2,1)]:
            u=cuboid(a,b,c,r,s,t)
            choices.append(frozenset((u,u^masks)))
        cubes.append(choices)
    standard=frozenset(cuboid(a,b,c,2,2,1) for a,b,c in product(range(0,L,2),range(0,M,2),range(3)))
    assert standard in states
    q=deque([standard])
    dist={standard:0}
    while q:
        T=q.popleft()
        for choices in cubes:
            for A in choices:
                if A<=T:
                    for B in choices:
                        V=(T-A)|B
                        assert V in states
                        if V not in dist:
                            q.append(V)
                            dist[V]=dist[T]+1
                    break
    assert len(dist)==len(states)
    assert max(dist.values())<=6*(L*M//4)**2
    print('%dx%dx3 tilings %d components 1 radius from standard %d'%(L,M,len(states),max(dist.values())))

def difference(T,U,n):
    # Oriented edges with black cell (even parity) at left.
    def step(x,y,dx,dy):
        a,b=((x,y),(x,y-1)) if dx else ((x-1,y),(x,y))
        sign=1 if sum(a)%2==0 else -1
        e=frozenset([a,b])
        return sign*((e in U)-(e in T))
    D={(0,0):0}
    for y in range(n+1):
        for x in range(n+1):
            for dx,dy in [(1,0),(0,1)]:
                z=x+dx,y+dy
                if max(z)>n:
                    continue
                v=D[x,y]+step(x,y,dx,dy)
                assert D.setdefault(z,v)==v
    return D

def rings():
    # Give each concentric ring of blocks its own alternating colour.
    # Pair consecutive cells around the outermost unit rim of each
    # two-cell-thick band and separately around the inner unit rim.
    n=14
    U={frozenset([(x,y),(x+1,y)]) for x in range(0,n,2) for y in range(n)}
    for offsets in product(range(2), repeat=n//2):
        T=set()
        for j,s in enumerate(offsets):
            w=n-2*j-1
            cells=[(j+i,j) for i in range(w)]+[(j+w,j+i) for i in range(w)]
            cells+=[(j+w-i,j+w) for i in range(w)]+[(j,j+w-i) for i in range(w)]
            for i in range(s,len(cells),2):
                T.add(frozenset((cells[i],cells[(i+1)%len(cells)])))
        assert len(T)*2==len(set.union(*(set(t) for t in T)))==n*n
        D=difference(T,U,n)
        vals=[]
        for j in (0,2,4,6):
            box=range(j,n-j+1)
            vals_here={D[x,y] for x,y in product(box,repeat=2) if min(x,y,n-x,n-y)==j}
            assert len(vals_here)==1
            vals.append(vals_here.pop())
        if all(vals[i]>vals[i-1] for i in range(1,len(vals))):
            assert vals[0]==0
            print('14x14 nested rings, offsets from outside to inside',vals)
            return
    raise AssertionError('failed to expose nonzero offset')

if __name__=='__main__':
    assert __debug__
    for L,M in [(1,4),(2,2),(2,6),(3,4),(4,5),(4,4),(4,6)]:
        graph(L,M)
    rings()
    if '--larger' in sys.argv:
        graph(4,8)
