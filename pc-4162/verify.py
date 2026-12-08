"""Finite consistency tests for the periodic-atom construction. Python 3.9+."""
from fractions import Fraction as F
from math import factorial
from itertools import product
import random

if not __debug__:
    raise RuntimeError("Enable assertions.")
O=(0,0,0)
X,Y,Z=(1,0,0),(0,1,0),(0,0,1)
P=(O,X,Y)
Q=(O,X,(2,0,0),Z)
def add(i,j):
    return tuple(a+b for a,b in zip(i,j))
def sub(i,j):
    return tuple(a-b for a,b in zip(i,j))
def flip(S,item):
    if item in S: S.remove(item)
    else: S.add(item)
def defects(U):
    F=set()
    for i in U:
        for c,t in enumerate((P,Q)):
            for j in t: flip(F,(c,sub(i,j)))
    return F
def relation(A):
    r=set()
    for c,i in A:
        for j in (Q,P)[c]: flip(r,sub(i,j))
    return r
def neighbors(v):
    c,i=v
    return {(d,add(sub(i,h),t)) for h in (Q,P)[c] for d,b in enumerate((Q,P))
            for t in b}-{v}
def groups(union):
    left=set(union)
    while left:
        q=[left.pop()]
        for v in q:
            take=neighbors(v)&left
            left.difference_update(take)
            q.extend(sorted(take))
        yield set(q)
def repair(d):
    # Solve Pu=a backwards, checking also Qu=b by direct substitution.
    frontier={i for c,i in d if c==0}
    ans=set()
    while frontier:
        assert len(ans)<200
        i=max(frontier,key=lambda j:(sum(j),j))
        ans.add(i)
        for v in P: flip(frontier,sub(i,v))
    assert defects(ans)==d
    return ans
def inside(x,S):
    return all(min(u)<=v<=max(u) for v,u in zip(x,zip(*S)))
def weight_power(d):
    return sum(3*i[0]+5*i[1]-4*i[2]+2*c-9 for c,i in d)
def exam(U,V):
    A,B=defects(U),defects(V)
    assert not relation(A) and not relation(B)
    AA,BB=A.copy(),B.copy()
    R,T=set(),set()
    G=list(groups(A|B))
    for C in G:
        sites=[i for c,i in C]
        for D,S,E in ((A,U,R),(B,V,T)):
            assert not relation(D&C)
            W=repair(C&D)
            assert all(inside(x,S) and inside(x,sites) for x in W)
            E.symmetric_difference_update(W)
        if inside(O,sites):
            AA.symmetric_difference_update(C&(A^B))
            BB.symmetric_difference_update(C&(A^B))
    assert R==U and T==V
    assert (O in repair(AA))==(O in V)
    assert (O in repair(BB))==(O in U)
    assert (AA|BB)==(A|B) and (AA&BB)==(A&B)
    assert weight_power(AA)+weight_power(BB)==weight_power(A)+weight_power(B)
    return len(G)
def test_repairs():
    for c in range(2):
        nn=neighbors((c,O))
        assert len(nn)<=24 and all(max(map(abs,i))<=2 for d,i in nn)
    sites=[O,X,Y,Z,(1,1,0),(0,1,1),(8,1,1),(-7,1,1)]
    count=many=0
    for mask in range(256):
        U={j for i,j in enumerate(sites) if mask >> i & 1}
        for vv in [set(),{O},{X,Z},set(sites)-U]:
            many+=exam(U,vv)>1
            count+=1
    rng=random.Random(4162)
    pool=list(product(range(-5,6),repeat=3))
    for j in range(128):
        many+=exam(set(rng.sample(pool,14))|{O},set(rng.sample(pool,9)))>1
        count+=1
    assert many>0
    print('Repair, range, common-disorder swap:',count,'pairs,',many,'with multiple union components')
def idx(i,L):
    a,b,c=[j%L for j in i]
    return a+L*(b+L*c)
def rank(rows):
    base={}
    for r in rows:
        while r:
            j=r.bit_length()-1
            if j in base: r^=base[j]
            else:
                base[j]=r
                break
    return len(base)
def torus(L):
    for f in (P,Q):
        for i in product(range(L),repeat=3):
            r=0
            for d in f: r^=1<<idx(add(i,d),L)
            yield r
def shift(w,L):
    return ((w<<1)&((1<<L)-1)) | (w>>(L-1))
def line(L):
    # Choose one row. Periodicity in the other axes imposes two cyclic equations.
    for j in range(L):
        x=y=1<<j
        for _ in range(L):
            x^=shift(x,L)
            y^=shift(y,L)^shift(shift(y,L),L)
        yield x^(1<<j)
        yield y^(1<<j)
def test_ranks():
    linecount={}
    for L in range(2,18):
        k=L**3-rank(torus(L))
        assert k==L-rank(line(L))
        linecount[L]=k
    print('Periodic kernel dimensions by full elimination and row recurrence:',linecount)
    for k in range(2,8):
        l=2**k-1
        assert l-rank(line(l))==l-1-2*(k%2==0)
        assert rank(line(l+1))==l+1
        assert rank(line(l+2))==l+2
    print('Periods 2^k-1, 2^k and 2^k+1 checked by recurrence for k=2,...,7')
def test_constants():
    assert sum(F(8**j,factorial(j)) for j in range(18))>2500
    assert [-10*m+2*m*m for m in (1,2)]==[-8,-12]
    r=F(96,2500)
    assert 3*r<F(1,8)
    q=F(125,2500)*(1+4*r+r*r)/(1-r)**4
    assert q<F(1,8) and (1-2*q)**2>F(9,16)
    print('One-site disorder-mean minus probability bounded by',q)
    print('Self-overlap lower bound from this estimate:',(1-2*q)**2)
if __name__=='__main__':
    test_constants()
    test_ranks()
    test_repairs()
