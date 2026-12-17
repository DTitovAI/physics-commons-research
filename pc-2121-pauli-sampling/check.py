"""Exact XOR, flag-state, and transcript checks. No external dependencies."""
from itertools import product, combinations
from functools import reduce
from operator import xor
from fractions import Fraction as Q

def total(y, I):
    return reduce(xor,(y[i] for i in I),0)

def correct(y, x, h):
    s = total(y,range(len(y)))
    I = next(I for k in range(h+1) for I in combinations(range(len(y)),k)
             if total(y,I)==s)
    rest = [i for i in range(len(y)) if i not in I]
    D = ()
    if len(I)%2:
        D = next(d for k in range(1,h+2) for d in combinations(rest,k)
                 if total(y,d)==0)
    first = [a if i in I else 0 for i,a in enumerate(y)]
    second = [(a^x) if (i in I or D and i==D[0]) else a if i in D else 0
              for i,a in enumerate(y)]
    assert all(first[i]!=second[i] for i in I)
    assert total(first,range(len(y)))==total(second,range(len(y)))==s
    assert not (set(I)&set(D)) and len(I)+len(D)<=2*h+1
    return len(D)

def labels():
    counts = [0]*4
    for h,L in [(1,3),(2,5)]:
        for y in product(range(2**h),repeat=L):
            for x in range(1,2**h):
                counts[correct(y,x,h)]+=1
    assert sum(counts)==3080 and all(counts[:3]) and counts[3]==0
    print("parity repairs, by size of D",counts)

def flag():
    flag = "IXZ IZX XIZ XXZ XZI XZX XZZ ZIX ZXI ZXX ZXZ ZZX IYY XYY YIY YXY YYI YYX YYZ YZY ZYY".split()
    assert len(set(flag))==len(flag)==21
    def comm(p,q):
        return (-1)**sum(x!=y and 'I' not in (x,y) for x,y in zip(p,q))
    for p in map(''.join, product('IXYZ',repeat=3)):
        a=3+sum(comm(p,q) for q in flag)
        assert a == (24 if p=='III' else 8 if p in flag else 0),p
        if p in flag:
            assert p.count('Y')%2==0 and any(z in p for z in 'XY') and any(z in p for z in 'ZY')
    assert (7-3)**2 < 9*8
    print("flag eigenvalues over 64 Pauli labels verified, 7/(3+3 sqrt(8)) < 1")

def coverage():
    # Two overlapping fitting sets, with deliberate disagreement off each set.
    target=[Q(k,10) for k in (1,2,3,4)]
    frames=[{0,1},{1,2,3},{0,3}]
    q=[[Q(k,10) for k in row] for row in [(1,2,7,0),(1,2,3,4),(1,4,1,4)]]
    law=[Q(0)]*4
    for i,(group,p) in enumerate(zip(frames,q)):
        assert sum(p)==1
        for y in group:
            assert p[y]==target[y]
            if i==next(j for j,g in enumerate(frames) if y in g):
                law[y]+=p[y]/len(frames)
    assert sum(law)==Q(1,3) and [v/sum(law) for v in law]==target
    print("three overlapping frames, acceptance",sum(law),"exact target recovered")

if __name__=="__main__":
    labels()
    flag()
    coverage()
