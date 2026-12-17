"""Geodesic surgery checks and an independent enumeration of nested-wall order."""
from itertools import product
from collections import Counter
from fractions import Fraction

def walks(q,n):
    for i in range(1,q+1,2):
        for deltas in product((-1,1),repeat=n-1):
            word=[i]
            for delta in deltas:word.append(word[-1]+delta)
            if 1<=min(word) and max(word)<=q:yield word

for q in (5,6,7,8):
    for j in range(10):
        a=Counter(w[j] for w in walks(q,10))
        b=Counter(w[j] for w in walks(q+1,10))
        for s in range(1,q+2):
            assert Fraction(sum(v for u,v in a.items() if u>=s),sum(a.values()))<=Fraction(
                         sum(v for u,v in b.items() if u>=s),sum(b.values()))
    print('free path single-site tails',q,q+1,'OK')
tests=0
for k in range(3,12):
    m=k+1
    for r in range(3,16,2):
        centers=range(0,r-2,2)
        for steps in product((-1,1),repeat=r):
            w=[m+1]
            for delta in steps:w.append(w[-1]+delta)
            if min(w)<1 or max(w)>2*k or w[-1]>m-2:continue
            z=[max(y,m+1-min(abs(i-c) for c in centers)) for i,y in enumerate(w)]
            assert all(abs(a-b)==1 for a,b in zip(z,z[1:]))
            assert min(z[:-2])>=m and z[-2]==m-1 and z[-1]<=m-2
            tests+=1
print('geodesic repairs tested',tests)
