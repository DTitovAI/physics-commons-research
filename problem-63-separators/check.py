"""Enumerate actual acyclic subsets and compare with the four-terminal identity."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod
from random import Random

if not __debug__:
    raise RuntimeError("Run without -O")
rng = Random(63082)
def forests(edges):
    names = sorted({0,1,2,3} | {i for u,v,_ in edges for i in (u,v)})
    def visit(i,p,w):
        if i == len(edges):
            yield p,w
            return
        yield from visit(i+1,p,w)
        u,v,t=edges[i]
        if p[u]!=p[v]:
            new={k:(p[u] if j==p[v] else j) for k,j in p.items()}
            yield from visit(i+1,new,w*t)
    yield from visit(0,{i:i for i in names},1)

def side(edges,i,j,k):
    D,A,X,Y,T=[0]*5
    for p,w in forests(edges):
        a,b,h=map(p.get,[i,j,k])
        if a==b==h:T+=w
        elif a==b:A+=w
        elif a==h:X+=w
        elif b==h:Y+=w
        else:D+=w
    A,x,y,t=[Q(v,D) for v in (A,X,Y,T)]
    g=t-A*(x+y)-x*y
    assert g*g+(A*(x+y)+x*y)*g <= A*x*y
    L=x+y
    if not L:
        assert not t
        return D,L,0,0
    r=x/L
    u=(t-A*L)/((1+L)*L)
    assert u<=r*(1-r)
    assert (u<r*(1-r)) == (0<r<1)
    return D,L,r,u

def prediction(blocks,links):
    H=1
    pts=[]
    for k,a,b in blocks:
        d,L,p,u=side(a,0,1,k)
        e,R,q,v=side(b,2,3,k)
        H*=d*e*(1+L+R)
        if L*R:
            pts.append((L*R/(1+L+R),p,u,q,v))
    for i,j,w in links:
        pts.append((Q(w),int(i==0),0,int(j==2),0))
    M=sum(x[0] for x in pts)
    if not M:return 0
    pi=[x[0]/M for x in pts]
    def centered(t):
        def dist(i,j):
            a,b=pts[i][t:t+2]
            c,d=pts[j][t:t+2]
            return a+c-2*a*c-b-d if i!=j else 0
        av=[sum(s*dist(i,j) for j,s in enumerate(pi)) for i in range(len(pi))]
        V=sum(p*r for p,r in zip(pi,av))/2
        return V, [[(x+y-2*V-dist(i,j))/2 for j,y in enumerate(av)] for i,x in enumerate(av)]
    A,X=centered(1)
    B,Y=centered(3)
    K=sum(s*X[i][i]*Y[i][i] for i,s in enumerate(pi))
    C=sum(s*t*X[i][j]*Y[i][j] for i,s in enumerate(pi) for j,t in enumerate(pi))
    assert min(A,B,K,C)>=0
    return H*H*M*M*(A*B+(1+M)*(K+(2+M)*C))

def test(blocks,links):
    edges=links+sum((a+b for _,a,b in blocks),[])
    z=x=y=t=0
    for p,w in forests(edges):
        a,b,c,d=map(p.get,range(4))
        z+=w
        if a!=b:x+=w
        if c!=d:y+=w
        if a!=b and c!=d and {a,b}!={c,d}:t+=w
    diff=x*y-z*t
    assert diff==prediction(blocks,links), (diff,blocks,links)
    return int(diff>0)

def sample(pairs):
    return [(i,j,rng.randrange(1,12)) for i,j in pairs]
base=list(product([0,1],[2,3]))
def mask(edges,m):
    return [t for k,t in enumerate(edges) if m>>k&1]
w=sample([(0,4),(1,4),(2,4),(3,4),(0,5),(1,5),(4,5),(2,6),(3,6),(4,6)])
links=sample([(0,2),(1,3)])
total=0
for k in range(4096):
    es=mask(w+links,k)
    total+=test([(4,[e for e in es if e in w[:2]+w[4:7]],
                     [e for e in es if e in w[2:4]+w[7:]])],[e for e in es if e in links])
print("All 4096 supports on a cyclic two-sided piece and two direct links, strict:",total)
total=0
for _ in range(128):
    blocks=[]
    for j in range(2):
        k=4+3*j
        halves=[]
        for a in (0,2):
            vs=[a,a+1,k,k+1+a//2]
            pairs=list(combinations(vs,2))
            halves.append(sample(rng.sample(pairs,rng.randint(2,4))))
        blocks.append((k,*halves))
    total+=test(blocks,sample(rng.sample(base,2)))
print("128 two-piece tests with arbitrary terminal edges and two cross links, strict:",total)
total=0
for _ in range(16):
    blocks=[(i,sample([(0,i),(1,i)]),sample([(2,i),(3,i)])) for i in range(4,7)]
    total+=test(blocks,sample(base))
print("16 three-star tests with all four direct links, strict:",total)
print("Direct Rayleigh differences equal squared normalization times the moment expression.")
