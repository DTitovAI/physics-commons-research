"""Check expansion, rectangular trimming, detours and interpolation constants."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
import json

# Cover a full dyadic step by the two transverse extensions.
rotations=0
for n in (3,6,12):
    old=range(6,2*n+1)
    new=range(6,4*n+1)
    types="FP"
    def key(x,A,y,B):
        return tuple(sorted(((x,A),(y,B))))
    covered={key(x,A,y,B) for x,y,A,B in product(old,old,types,types)}
    for fixed in (old,new):
        additions=set()
        for d,v,A,B in product(range(2*n+1,4*n+1),fixed,types,types):
            # Base A, base P, rotated error F.
            assert all(key(2*n,a,v,B) in covered for a in (A,'P','F'))
            additions.add(key(d,A,v,B))
            rotations+=1
        covered.update(additions)
    assert all(key(x,A,y,B) in covered for x,y,A,B in product(new,new,types,types))

# Compare the longest remaining side to the other four distances.
def trims(ds):
    d=min(ds)
    count=Counter()
    while max(ds)>d:
        r=max(ds)
        i=ds.index(r)
        for j in range(3):
            if i//2!=j:
                size=ds[2*j]+ds[2*j+1]+j+1
                assert 6<=size<=2*r+3 and size<=4*(r-1)
        count[r]+=1
        assert count[r]<=6
        ds[i]-=1
    assert ds==[d]*6
    return sum(count.values())

trimming=sum(trims(list(q)) for q in product((3,5,10,23),repeat=6))
trimming+=trims([3,3,3,3,7,10001])

# Detours are lists of unoriented edges represented by their positive tails.
checks=0
for L in range(6,34):
    R=1<<(L-1).bit_length()
    for m in range(1,L+1):
        for u in {m,R}:
            r=int(u**0.5)
            usage=Counter()
            assert r<L
            for i in range(r):
                edges=[('x',x,0) for x in range(i)]
                edges+=[('y',i,y) for y in range(m)]
                edges+=[('x',x,m) for x in range(i)]
                assert len(edges)==len(set(edges))<=10*L
                usage.update(edges)
            squared=sum(Q(k,r)**2 for k in usage.values())
            assert squared<=2*r+Q(m,r)
            checks+=1

# Normalize the error in (17) by sqrt(b), with both input constants one.
greatest=0
for k in range(101):
    d=2**(0.75*k)
    for a in range(k-1,-1,-1):
        d=d/2+2**(0.75*a)
    assert d<=1/(1-2**(-0.25))+1e-12
    greatest=max(greatest,d)
print(json.dumps(dict(transverse_extensions=rotations,face_trims=trimming,
                      detour_tests=checks,interpolation_factor=round(greatest,8)),
                 sort_keys=True))
