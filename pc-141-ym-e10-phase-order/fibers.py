"""Enumerate the threshold and penalty tests exactly. Check the moment weights near a null phase."""
from fractions import Fraction as F
from itertools import product
from math import comb
import json
X=range(4)
R=[(F(1,4),F(3,4)),(F(3,4),F(1,4)),(F(1,2),F(1,3)),(F(1,8),F(1,5))]
def feasible(rows):
    return min(max([F(0)]+[r[i] for r in rows]) for i in X)==0
n=0
for mask in product([0,1],repeat=4):
    if not any(mask):continue
    p=[1-m for m in mask]
    for num in range(1,32):
        q=F(num,32)
        gs=[[(r[j]-q)*(1-r[j])**2 for r in R] for j in range(2)]
        active=[max(r) for m,r in zip(mask,R) if m]
        assert feasible([p]+gs)==(min(active)<=q)
        bad=False
        for g in gs:
            assert max(g[i]-2*p[i] for i in X)==max(g[i] for i in X if mask[i])
            positive=[v for v in g if v>0]
            b=min(positive) if positive else F(1)
            bad|=feasible([p,[b-v for v in g]])
        assert (not bad)==(max(active)<=q)
        n+=1
assert n==465
# For the Lebesgue example, integrate x^k (1-x^2)^(2j) by exact expansion.
def integral(j,k):
    return sum(F((-1)**l*comb(2*j,l),2*l+k+1) for l in range(2*j+1))
for j in range(51):
    v=integral(j,2)/integral(j,0)
    assert v==F(1,4*j+3)
print(json.dumps(dict(threshold_cases=n,moment_cases=51,last_mean=str(v))))
