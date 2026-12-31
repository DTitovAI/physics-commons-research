"""Python 3, standard library. Exact occupation tests with rational orthogonal networks."""
from fractions import Fraction as F
from itertools import product, combinations, permutations
from math import factorial, prod, sqrt
from collections import defaultdict
from random import Random

rng = Random(319)
def reflection(a):
    d = sum(x*x for x in a)
    return [[F(i==j)-F(2*x*y,d) for j,y in enumerate(a)] for i,x in enumerate(a)]
def mult(U,V):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*V)] for row in U]
def add(b,r):
    return tuple(x+(i==r) for i,x in enumerate(b))
def amps(U,skip):
    n=len(U)
    z={(0,)*n:F(1)}
    for i in range(n):
        if i in skip: continue
        v=defaultdict(F)
        for b,c in z.items():
            for r in range(n):
                if U[r][i]: v[add(b,r)]+=U[r][i]*c
        z={b:c for b,c in v.items() if c}
    assert sum(fact(b)*c*c for b,c in z.items())==1
    return z
def fact(b):
    return prod(map(factorial,b))

def check(U):
    n=len(U)
    I=range(n)
    pairs=list(product(I,repeat=2))
    off=list(permutations(I,2))
    m=len(off)
    V=amps(U,[])
    H=[amps(U,[i]) for i in I]
    D={(i,j):amps(U,[i,j]) for i,j in combinations(I,2)}
    p=[[x*x for x in row] for row in U]
    ss=[n*sum(z*z for z in row)-1 for row in p]
    t1=F()
    for a in set().union(*H):
        c=[h.get(a,F()) for h in H]
        for r in I:
            y=sum(U[r][i]*c[i] for i in I)
            assert y==(a[r]+1)*V.get(add(a,r),0)
            if y: t1+=fact(a)*sum((U[r][i]*c[i]-y/n)**2 for i in I)
    assert sum(ss)<=n*t1
    th=F()
    norms=defaultdict(F)
    blocks=tests=0
    for b in set().union(*D.values()):
        R=[[F() if i==j else D[min(i,j),max(i,j)].get(b,F()) for j in I] for i in I]
        RU=mult(R,list(zip(*U)))
        B=mult(U,RU)
        for i,r in pairs: assert RU[i][r]==(b[r]+1)*H[i].get(add(b,r),0)
        Z=sum(x*x for row in R for x in row)
        assert Z==sum(x*x for row in B for x in row)
        h=[sum(x*x for x in row)/Z for row in R]
        t=n*sum(x*x for x in h)-1
        th+=Z*fact(b)*t/m
        ab=sum(abs(x) for row in B for x in row)
        for r,l in pairs:
            assert B[r][l]==(b[r]+1)*(b[l]+1+(r==l))*V.get(add(add(b,r),l),0)
            norms[r,l]+=fact(b)*B[r][l]**2
            if not B[r][l]: continue
            q=n*n*sum(p[r][i]*p[l][j]*R[i][j]**2 for i,j in off)/Z
            assert float(q)+1e-10>=1-sqrt(ss[r]*ss[l])-2*(1+sqrt(ss[r])+sqrt(ss[l]))*sqrt(t)
            if r!=l:
                phase=[1 if U[r][i]*U[l][i]>=0 else -1 for i in I]
                g=sum(abs(U[r][i]*U[l][i]) for i in I)
                mu=max(abs(sum(phase[i]*U[u][i]*U[v][i] for i in I))
                       for u,v in pairs if (u,v) not in [(r,l),(l,r)])
                assert 2*(g+mu)*abs(B[r][l])<=mu*ab
            tests+=1
        blocks+=1
    for r,l in pairs:
        assert norms[r,l]==1+(r==l)-2*sum(p[r][i]*p[l][i] for i in I)
    assert sum(norms.values())==m and th<=t1
    return blocks,tests

cases=[]
for n in range(3,7):
    a=reflection([1]*n)
    cases+=[mult(a,a),a,reflection([0]+list(range(1,n)))]
    for _ in range(2):
        cases.append(mult(a,reflection([rng.randrange(1,6) for i in range(n)])))
cases.append([[F((-1)**(bin(i&j).count('1')),2) for j in range(4)] for i in range(4)])
counts=[check(U) for U in cases]
print("rational networks",len(cases),"nonzero blocks",sum(b for b,t in counts),
      "supported ordered completions",sum(t for b,t in counts))
# The two orientations of each edge contribute the same Fourier monomial.
for n in range(5,101):
    edges=[(0,3,1),(3,0,1),(1,2,-1),(2,1,-1)]
    assert len(set(r for r,t,c in edges))==4
    for j in range(n):
        coef=defaultdict(int)
        for r,t,c in edges: coef[(r+t)*j%n]+=c
        assert not any(coef.values())
print("abstract four-entry cancellation, N = 5 through 100")
# Artificial symmetric couplings independent of the physical examples.
for z in range(2000):
    n=rng.randrange(2,13)
    score=[[rng.random()**18 for i in range(n)] for j in range(n)]
    p=[[score[i][j]+score[j][i] for j in range(n)] for i in range(n)]
    Z=sum(map(sum,p))
    p=[[x/Z for x in row] for row in p]
    h=list(map(sum,p))
    t=sqrt(sum((n*x-1)**2 for x in h)/n)
    lam=[min(1,1/(n*x)) for x in h]
    d=[1/n-lam[i]*sum(x*l for x,l in zip(row,lam)) for i,row in enumerate(p)]
    assert min(d)>=-1e-12 and sqrt(n*sum(x*x for x in d))<=2*t+1e-12
print("additional fractional trimming tests",z+1)

