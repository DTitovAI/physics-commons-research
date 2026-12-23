"""Finite consistency and failure tests for the slab construction. Standard library."""
from collections import Counter
from itertools import product
from fractions import Fraction as F
from random import Random
from math import exp

def edge(a,b):
    return tuple(sorted((a,b)))
def face(a,b,c,d):
    return {edge(a,b),edge(b,c),edge(c,d),edge(d,a)}
def odd(chain):
    deg=Counter(v for e in chain for v in e)
    return {v for v,k in deg.items() if k%2}
def projection(chain):
    out=set()
    for a,b in chain:
        if a[:2]!=b[:2]:
            out^={edge(a[:2],b[:2])}
    return out
def cycles(chain,L):
    assert not odd(chain)
    return tuple(sum(abs(u[i]-v[i])==L-1 for u,v in chain)%2 for i in (0,1))
def row_masks(L,W,axis):
    def v(i,j):
        a,b=i%L,1
        return (a,b,j) if axis==0 else (b,a,j)
    for i in range(L):
        yield {edge(v(i,0),v(i+1,0))},True
        for j in range(W):
            yield face(v(i,j),v(i+1,j),v(i+1,j+1),v(i,j+1)),False
        yield {edge(v(i,W),v(i+1,W))},False
def check_chain(s):
    a=odd(s)
    assert all(v[2] in (0,W) for v in a)
    top={v[:2] for v in a if v[2]==0}
    assert len(top)%2==0
    return top
def energy(s):
    a=check_chain(s)
    m={v[:2] for v,u in s if v[2]==0 and u[2]==1}
    or_bonds={edge((x,y),((x+dx)%L,(y+dy)%L)) for x,y in m for dx,dy in ((1,0),(-1,0),(0,1),(0,-1))}
    return 3*len(s)+2*len(a)+len(m&a)+len(or_bonds)
rng=Random(1404)
cases=0
for L,W in [(4,1),(5,2),(7,4),(11,5)]:
    for axis in range(2):
        s=set()
        code=set()
        moves=list(row_masks(L,W,axis))
        samples=[set()]
        for _ in range(12):
            b=set()
            for i in range(30):
                x,y,z=rng.randrange(L),rng.randrange(L),rng.randrange(W)
                if i%3==0:
                    b^={edge((x,y,0),((x+1)%L,y,0))}
                else:
                    b^=face((x,y,z),(x,(y+1)%L,z),(x,(y+1)%L,z+1),(x,y,z+1))
            samples.append(b)
        for p,top in moves:
            s^=p
            if top:code^=projection(p)
            assert check_chain(s)==odd(code)
            assert len(s)<=2*W+1
            for b in samples:
                assert len(check_chain(s))<=2
                assert energy(b^s)-energy(b)<=3*(2*W+1)+2*2+4+8
                cases+=1
        assert not s and cycles(code,L)[axis]==1
print("PASS: path masks in both directions, arbitrary backgrounds, comparisons",cases)
# Tiny cylinder strip, one direction only for exhaustively testing the parity count.
L,W=3,2
E=sorted(set().union(*(s for s,_ in row_masks(L,W,0))))
tally=Counter()
for bits in product(range(2),repeat=len(E)):
    s={e for e,b in zip(E,bits) if b}
    ends=odd(s)
    if any(v[2] not in (0,W) for v in ends):continue
    marked={v for e in s for v in e if v[2]==0}
    while True:
        enlarged=marked|{y for e in s if marked.intersection(e) for y in e}
        if enlarged==marked:break
        marked=enlarged
    if not any(v[2]==W for v in marked):continue
    k=sum(v[2]==0 for v in ends)%2
    tally[k,len(s)]+=1
assert min(n for k,n in tally if k==0)==2*W
assert min(n for k,n in tally if k==1)==W
print("PASS: first through cost at W=2 is 4, dropping even top parity reduces it to 2")
# K=0, exp(beta)=2, J=Delta=g=1. Off-diagonal monomial coefficient
# before the positive time factorial. Compute from the full Boolean flip generator.
def w(e):
    return F(1,1+F(2)**e)
def rate(m,b):
    return w(3+((b>>m)&1))
def B(i,b):
    occupied=((b>>i)&1)
    left=(occupied^((b>>(i-1))&1))
    right=(occupied^((b>>(i+1))&1))
    return w(4-2*(left+right+2*occupied))
from itertools import permutations
def action(p,b,m):
    if len(p)==0:return rate(m,b)
    return B(p[0],b)*(action(p[1:],b^(1<<p[0]),m)-action(p[1:],b,m))
for m in range(1,6):
    a=[action(p,1,m)-action(p,0,m) for p in permutations(range(1,m+1))]
    assert sum(x!=0 for x in a)==1
    assert sum(a)==(w(2)-w(4))**m*(w(4)-w(3))
    assert w(-m)/w(m)==2**m
print("PASS: unique influence monomial and nonzero response up to five faces, exact rational rates")

# Check distinct move supports across all translated logical paths, with species and direction fixed.
def shifted_support(mask,axis,shift,L):
    def translate(x):
        site=list(x)
        site[1-axis]=(site[1-axis]+shift)%L
        return tuple(site)
    return frozenset(edge(translate(a),translate(b)) for a,b in mask)
total=0
for L,W in [(4,1),(5,2),(7,4),(11,5)]:
    for axis in range(2):
        moves=[(shifted_support(p,axis,k,L),top)
               for p,top in row_masks(L,W,axis) for k in range(L)]
        assert len(set(moves))==len(moves)==L*L*(W+2)
        total+=len(moves)
print("PASS: distinct generator labels across each full family of translated paths, tests",total)
