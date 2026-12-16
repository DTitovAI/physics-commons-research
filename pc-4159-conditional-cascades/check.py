"""Finite exact tests for the two covariance operations and the refinement cost."""
from itertools import product
from fractions import Fraction as F
from random import Random

rng=Random(4159)
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def avg(xs):
    return sum(xs,F(0))/len(xs)
def mean(z):
    return [avg(x) for x in zip(*z)]
def cov(z):
    m=mean(z)
    return [[avg([(x[i]-a)*(x[j]-b) for x in z]) for j,b in enumerate(m)]
            for i,a in enumerate(m)]
def hs(A,B):
    return sum(dot(a,b) for a,b in zip(A,B))
def quad(A,x):
    return dot(x,[dot(row,x) for row in A])
def direct(l,r):
    v=[dot(a,b) for a,b in product(l,r)]
    return avg([u*u for u in v])-avg(v)**2
def check(l,r):
    x,y=mean(l),mean(r)
    A,B=cov(l),cov(r)
    return direct(l,r)==hs(A,B)+quad(A,y)+quad(B,x)
spins=[tuple(F(x,2) for x in w) for w in product([-1,1],repeat=4)]
assert all(dot(u,u)==1 for u in spins)
N=0
nonzero=0
for _ in range(40):
    laws=[rng.choices(spins,k=5) for i in range(3)]
    means=list(map(mean,laws))
    m=mean(means)
    A=cov(means)
    tr=sum(A[i][i] for i in range(4))
    assert tr==avg([dot(u,u) for u in means])-dot(m,m)
    assert direct(means,means)==hs(A,A)+2*quad(A,m)<=2*tr
    T=list(map(cov,laws))
    V=[[avg([a[i][j] for a in T]) for j in range(4)] for i in range(4)]
    assert hs(V,V)==avg([hs(a,b) for a,b in product(T,repeat=2)])
    assert avg([direct(l,r) for l,r in product(laws,repeat=2)])==hs(V,V)+2*avg([quad(V,x) for x in means])
    nonzero+=int(hs(V,V)!=avg([hs(a,a) for a in T]))
    for l,r in product(laws,repeat=2):
        assert check(l,r)
        N+=1
assert nonzero
print("Variance expansions",N,"refinement and conditional thermal means",40)
print("Defects from squaring before the average",nonzero)

# Two-level predictive law. Verify mixed monomials exactly for every possible
# partition history generated here, including the one-replica prediction.
a,b=F(1,4),F(3,5)
coords=[(F(1,10),F(1,5)),(F(1,2),F(1,5)),(F(3,4),F(9,10))]
def moment(i,j,k):
    x,y=coords[k]
    return x**i*y**j
def nexts(h):
    r=len(h)
    for g in sorted(set(x for x,y in h)):
        labs=[y for x,y in h if x==g]
        for y in sorted(set(labs)):
            yield (g,y),(labs.count(y)-b)/r
        yield (g,max(labs)+1),(len(set(labs))*b-a)/r
    yield (max(x for x,y in h)+1,0),a*len(set(x for x,y in h))/r
def lev(x,y):
    return int(x[0]==y[0])+int(x==y)
def walk(h):
    n=len(h)
    rows=list(nexts(h))
    assert sum(w for c,w in rows)==1
    for x in sorted(set(h)):
        for i,j in [(1,0),(0,1),(1,2),(3,1)]:
            m=[moment(i,j,k) for k in range(3)]
            un=a*m[0]+(b-a)*m[1]+(1-b)*m[2]
            assert n*sum(w*m[lev(x,c)] for c,w in rows)==un+sum(m[lev(x,y)] for y in h)-m[2]
    return 1 if n==5 else 1+sum(walk(h+[c]) for c,w in rows)
print("Labelled hierarchy prefixes through five indices",walk([(0,0)]))
