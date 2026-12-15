"""Check the composition against direct forest sums on labelled graphs."""
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random
from math import prod
import identity as I
if not __debug__:raise SystemExit('assertions required')
rng=Random(63100)
# This enumeration keeps the connected components of the entire graph.
def forests(edges):
    def visit(i,a,w):
        if i==len(edges):
            yield a,w
            return
        yield from visit(i+1,a,w)
        u,v,t=edges[i]
        if a[u]!=a[v]:
            yield from visit(i+1,tuple(a[u] if r==a[v] else r for r in a),w*t)
    yield from visit(0,tuple(range(10)),1)
def brute(edges):
    z=x=y=h=0
    for p,w in forests(edges):
        a,b,c,d=p[:4]
        z+=w
        if a!=b:x+=w
        if c!=d:y+=w
        if a!=b and c!=d and {a,b}!={c,d}:h+=w
    return x*y-z*h
def profile(edges):
    p={r:0 for r in I.words}
    for a,w in forests(edges):
        b=tuple(a.index(r) for r in a[:4])
        p[b]+=w
    H=p.pop(I.one)
    Y=I.logexp({k:I.fmpq(v,H) for k,v in p.items()},-1)
    return H,{k:Q(int(v.numerator),int(v.denominator)) for k,v in Y.items()}
def test(pieces,expected):
    H=1
    L={k:Q(0) for k in I.words}
    for piece in pieces:
        c,r=profile(piece)
        H*=c
        for k in L:L[k]+=r[k]
    q,g,h0,h,k=I.data(L)
    m=sum(q)
    if m:
        x=(q[0]+q[1])/m
        y=(q[0]+q[2])/m
        C=q[0]-m*x*y
        X=m*x*(1-x)-g[2]-g[3]
        Y=m*y*(1-y)-g[0]-g[1]
        delta=X*Y+(1+m)*(m*I.moment(q,g,h0,h,x,y)+(2+m)*C*C+2*h*C-k)
    else:delta=0
    z=brute(sum(pieces,[]))
    assert z==H*H*delta and z>=0
    if expected:assert z>0
    return int(z>0)
def batch(K):
    return [(i,j,rng.randrange(1,12)) for i,j in K]
def make(i,u,v):
    return batch([(0,i),(u,i),(1,i+1),(v,i+1),(i,i+1)])
base=make(4,2,3)+make(6,3,2)
count=strict=0
for mask in range(1024):
    w=[[(a,b,v) for k,(a,b,v) in enumerate(base) if k//5==j and mask>>k&1] for j in range(2)]
    strict+=test(w,any(len(t)==5 for t in w))
    count+=1
for i in range(24):
    u=2+i%2
    w=[make(4,2,3),make(6,u,5-u)]
    if i<8:w+=[batch([(0,8),(1,8),(2,8),(3,8)])]
    elif i<16:w+=[batch([(0,8),(1,8),(8,9),(0,9),(9,3)])]
    else:w+=[batch([(0,8),(1,8),(8,9),(2,9),(3,9)])]
    strict+=test(w,True)
    count+=1
print(count,"exact graph checks,",strict,"strict,",count-strict,"zero")
