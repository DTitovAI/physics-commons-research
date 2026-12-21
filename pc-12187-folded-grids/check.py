"""Exact combinatorial tests of folding, periodic rules and coherence bounds."""
from itertools import combinations, product
from math import comb
from fractions import Fraction as Fr

for m in range(2,19):
    def f(i):
        i %= 2*m
        return min(i,2*m-1-i)
    counts = {}
    for x,y in product(range(2*m),repeat=2):
        a,b = f(x), f(y)
        counts[a,b] = counts.get((a,b),0)+1
        for dx,dy in [(1,0),(0,1)]:
            assert abs(f(x+dx)-a)+abs(f(y+dy)-b)<=1
    assert len(counts)==m*m and set(counts.values())=={4}
print('folds: sides 4 through 36, all fibres and positive edges OK')

def legal(L,b):
    def nxt(i):
        if i==b-1:
            return [0,b]
        return [i+1] if i<b else [0]
    def visit(seq):
        if len(seq)==L:
            if seq[0] in nxt(seq[-1]):
                yield tuple(seq)
            return
        for v in nxt(seq[-1]):
            yield from visit(seq+[v])
    for k in range(b+1):
        yield from visit([k])

cases=0
for b in range(3,8):
    for L in range(b,b*5+1):
        words=list(legal(L,b))
        grids=set()
        for s in words:
            U=tuple(i for i,x in enumerate(s) if x==0)
            assert U and U not in grids
            grids.add(U)
            assert s.count(b)==L-b*len(U)
            assert all(s.count(j)==len(U) for j in range(b))
            gaps=[(y-x-1)%L+1 for x,y in zip(U,U[1:]+U[:1])]
            assert all(g in (b,b+1) for g in gaps)
        n,r=divmod(L,b)
        counts=[w.count(b) for w in words]
        if n>=r:
            assert min(counts)==r
            assert counts.count(r)*n==L*comb(n,r)
            assert all(c==r or c>=r+b for c in counts)
        else:
            assert not words
        cases+=1
print('cyclic transition counts, weights and distinct marker sets:',cases)

def mark(x,y,U,V):
    if x in U:
        return 2 if y in V else 0
    return 1 if y in V else None
checks=0
for L,b in [(10,3),(11,3),(14,4),(17,4),(18,5)]:
    sets=[frozenset(i for i,t in enumerate(w) if t==0) for w in legal(L,b) if w.count(b)==L%b]
    n=L//b
    # Simultaneously translate the first grid in each direction to fix a marker at zero.
    for U,V in product([s for s in sets if 0 in s],repeat=2):
        for W,Z in product(sets,repeat=2):
            if (U,V)==(W,Z):
                continue
            a=len(U-W)
            d=len(V-Z)
            # Count flag factors without using any property of the payload.
            half=a*(n-d)+d*(n-a)
            zero=a*d
            assert 2*half>=n or 4*zero>=n*n
            if checks%509==0:
                pairs=[(mark(x,y,U,V),mark(x,y,W,Z)) for x,y in product(range(L),repeat=2)]
                diff=[p for p in pairs if None not in p and p[0]!=p[1]]
                assert len([p for p in diff if 2 in p])==2*half
                assert len([p for p in diff if 2 not in p])==2*zero
            checks+=1
print('distinct paired grids tested:',checks)

# Count good regular phases by direct enumeration.
for m in range(3,18):
    b=m+1
    R=((0,0),(1,0),(0,2))
    h=sum(all(1<=i+x<=m and 1<=j+y<=m for x,y in R) for i,j in product(range(b),repeat=2))
    assert h==(m-1)*(m-2)
    assert 2*(1-Fr(h,b*b)) <= Fr(10,m)
print('non-square patch phase count OK')

# Exact conditional residual calculation with noncommuting Pauli tests.
weights=[Fr(1,1000),Fr(8,1000),Fr(991,1000)]
branches=[(Fr(0),Fr(1)),(Fr(3,5),Fr(4,5)),(Fr(12,13),Fr(5,13))]
z=sum(p*(x*x-y*y) for p,(x,y) in zip(weights,branches))
t=sum(2*p*x*y for p,(x,y) in zip(weights,branches))
res=[((1-z)*x)**2+((-1-z)*y)**2+(y-t*x)**2+(x-t*y)**2 for x,y in branches]
avg=sum(p*s for p,s in zip(weights,res))
assert avg==2-z*z-t*t
assert min(res)<=avg<max(res)
print('weighted residual selection OK')
