"""Exact finite checks of the averaging and pinning arguments."""
from itertools import product
from fractions import Fraction as F
from math import log, sqrt, pi, dist, e
from collections import Counter,defaultdict
from random import Random

def rot(p,n):
    x,y=p
    for _ in range(n):x,y=-y,x+y
    return x,y
D=[rot((1,0),i) for i in range(6)]
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def edge(x,y):return tuple(sorted((x,y)))
def edges(I):
    return sorted(edge(x,add(x,d)) for x in I for d in D[:3] if add(x,d) in I)

def projected(p,d):
    # twice the inner product in the Gram metric
    return p[0]*(2*d[0]+d[1])+p[1]*(d[0]+2*d[1])

def replay(M,k,irregular):
    H=set(product(range(M+1),repeat=2))
    holes={(3,4),(7,7),(M-3,M-2)} if irregular else set()
    I=set(product(range(1,M),repeat=2))-holes
    P=set(product(range(k+1),repeat=2))
    free=set(product(range(1,k),repeat=2))
    E=edges(P)
    rng=Random(137*M+k)
    U={p:(rng.randint(-30,30),rng.randint(-30,30)) if p in I else (0,0) for p in sorted(H)}
    slack={}
    for x,y in edges(H):
        d=y[0]-x[0],y[1]-x[1]
        slack[edge(x,y)]=300+projected(U[y],d)-projected(U[x],d)
    assert min(slack.values())>0
    assert len(slack)==3*M**2+2*M and sum(slack.values())==300*len(slack)
    visits={b:Counter() for b in E}
    groups=defaultdict(list)
    for r in range(6):
        block={x:rot(x,r) for x in P}
        for origin in sorted(I):
            patch={x:add(origin,h) for x,h in block.items()}
            if not set(patch.values())<=I:continue
            groups[r,origin[0]%k,origin[1]%k].append(patch)
    assert len(groups)==6*k*k
    B=0
    for group in groups.values():
        rim=set()
        used=set()
        for patch in group:
            B+=1
            for v in free:
                assert patch[v] not in used
                used.add(patch[v])
            rim.update(patch[x] for x in P-free)
            for b in E:
                x,y=b
                g=edge(patch[x],patch[y])
                visits[b][g]+=1
                dx=y[0]-x[0],y[1]-x[1]
                dy=patch[y][0]-patch[x][0],patch[y][1]-patch[x][1]
                assert projected(rot((2,-3),D.index(dy)-D.index(dx) if D.index(dy)>=D.index(dx)
                                     else 6+D.index(dy)-D.index(dx)),dy)==projected((2,-3),dx)
        assert not used&rim
        pins=I-used
        for j in [0,1]:
            total=0
            for l in range(1,M):
                prev=(0,l) if j==0 else (l,0)
                for t in range(1,M):
                    q=(t,l) if j==0 else (l,t)
                    if q not in pins:continue
                    v=(1,0) if j==0 else (0,1)
                    diff=300*(q[j]-prev[j])+projected(U[q],v)-projected(U[prev],v)
                    assert diff>0
                    total+=diff
                    prev=q
            assert total<=300*M*M
    maximum=max(max(s.values()) for s in visits.values())
    assert maximum==2
    for counter in visits.values():
        assert sum(counter.values())==B
        assert sum(slack[g]*c for g,c in counter.items())<=2*sum(slack.values())
    print('M=%d k=%d holes=%d tiles=%d reference edges=%d max multiplicity=%d' %
          (M,k,len(holes),B,len(E),maximum))

def exact_k2():
    # One free site. Coordinates are its projections onto the two basis axes.
    vertices=[(1,1),(0,1),(-1,0),(-1,-1),(0,-1),(1,0)]
    assert all(max(abs(x),abs(y),abs(y-x))==1 for x,y in vertices)
    projected_area=sum(F(a*d-b*c,2) for (a,b),(c,d) in zip(vertices,vertices[1:]+vertices[:1]))
    assert projected_area==3
    a=sqrt(3)/2
    s2=log(3/a)/4
    beta=3/4
    lo=s2+2*(1-beta)*log(.5)+beta*log(pi/64)
    hi=s2+beta*(2*log(e/beta)-log(a))
    print('k=2 volume = 2 sqrt(3), s2 = %.9f, bracket [%.7f, %.7f] (rounded)'%(s2,lo,hi))
    # Pinning penalty widths depend only on k.
    for k in [10,100,1000,10000]:
        beta=1-(1-1/k)**2
        width=beta*(2*log(e/beta)-log(a))-2*(1-beta)*log(1-1/k)-beta*log(pi/(16*k*k))
        print('k=%d width=%.9f'%(k,width))

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    for k in (2,3,5,7):
        for holes in (False,True):replay(4*k+5,k,holes)
    exact_k2()
