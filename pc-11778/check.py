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
R=((0,-1),(1,-1))
h=Q(1,2)
# Coefficients cf. the Euclidean pairing with e, e+f, f, -e, -e-f, -f.
K=[(1,-h),(h,h),(-h,1),(-1,h),(-h,-h),(h,-1)]
assert area(K)==Q(9,4) and set(K)=={(-x,-y) for x,y in K}
translation_test(R,K)
short=[]
for x,y in product(range(-40,41),repeat=2):
    if not (x or y):
        continue
    q=x*x-x*y+y*y
    l=norm(K,(x,y))
    assert l*l>=Q(3,4)*q and q%3!=2
    assert (l==1 if q==1 else l>=Q(3,2))
    if l==1:
        short.append((x,y))
assert len(short)==6
print("Shortest lattice vectors:",short)
print("pi times torus area:",area(K),"pi times quotient area:",area(K)/3)
print("Sharp constant and previous bound: %.12f %.12f"%(sqrt(3*pi/area(K)),sqrt(3*pi/2)))
