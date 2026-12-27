"""Exact affine checks in lattice coordinates. Run with python3 -I -B check.py."""
from fractions import Fraction as Q
from itertools import product, permutations
from math import pi, sqrt

def mul(A,v):
    return tuple(sum(a*x for a,x in zip(row,v)) for row in A)

def sub(p,q):
    return tuple(a-b for a,b in zip(p,q))

def add(p,q):
    return tuple(a+b for a,b in zip(p,q))

def det(p,q):
    return p[0]*q[1]-p[1]*q[0]

def area(P):
    return abs(sum(det(a,b) for a,b in zip(P,P[1:]+P[:1]))) / Q(2)

def norm(P,v):
    return max(mul(P,v))

def translation_test(R,K):
    """Class representatives mod one, both possible choices of local generator."""
    assert det(*R)==1
    assert det(sub((1,0),R[0]),sub((0,1),R[1]))==3
    assert {mul(tuple(zip(*R)),p) for p in K}==set(K)
    assert all(mul(R,mul(R,mul(R,v)))==v for v in [(1,0),(0,1)])
    reps=[(Q(i,3),Q(j,3)) for i,j in product(range(3),repeat=2)]
    fixed=[p for p in reps if all(x.denominator==1 for x in sub(p,mul(R,p)))]
    assert len(fixed)==3
    count=0
    for p,q in permutations(fixed,2):
        for i,j in product(range(-4,5),repeat=2):
            d=sub(add(p,(i,j)),q)
            for v in [sub(d,mul(R,d)),sub(d,mul(R,mul(R,d)))]:
                assert all(x.denominator==1 for x in v) and v!=(0,0)
                assert norm(K,v)>=1
                count+=1
    print("Fixed classes:",len(fixed),"ordered opposite-meridian products tested:",count)
    print("Control, identical centre:",sub(fixed[0],mul(R,fixed[0]))==(0,0))

assert __debug__
R=((0,1),(-1,-1))
K=[(1,0),(0,1),(-1,-1)]
D=[(1,0),(0,1),(-1,0),(0,-1)]
assert area(K)==Q(3,2) and area(D)==2
translation_test(R,K)
for P in [K,D]:
    assert min(norm(P,v) for v in product(range(-40,41),repeat=2) if v!=(0,0))==1
assert norm(K,(1,1))==1 and norm(K,(-1,-1))==2
print("pi times quotient areas:",area(K)/3,area(D)/4)
print("Constants c3, c4 and old four-end bound: %.12f %.12f %.12f"%
      (sqrt(3*pi/area(K)),sqrt(2*pi/area(D)),2*sqrt(pi/3)))
centres=list(product([Q(0),Q(1,2)],repeat=2))
for c in centres:
    assert min(norm(D,sub(c,d)) for d in centres if d!=c)==Q(1,2)
    for sign,x,y in product([-1,1],range(-5,6),range(-5,6)):
        image=add((sign*c[0],sign*c[1]),(x,y))
        v=sub(image,c)
        assert all(a.denominator==1 for a in v)
        assert v==(0,0) or norm(D,v)>=1
print("Four-centre tests passed. Minimum inter-centre distance: 1/2")
