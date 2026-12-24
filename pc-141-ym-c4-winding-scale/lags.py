"""Exact small checks for the two inequalities with no spectral cutoff."""
from fractions import Fraction as F
import json
scalar=anchors=bad=0
for h in range(1,61):
    for r in (F(0), F(1,15), F(1,2), F(99,100), F(1), F(101,100), F(5,4), F(8)):
        q=sum(r**i for i in range(h))/h
        up=h*(1-r)+(1+r**(h+1))/2
        assert up>=1/q
        for g,a in ((F(1),F(0)),(F(-3,7),F(5,2)),(F(1)/q,F(1))):
            assert q*g*g>=2*g*a-up*a*a
            scalar+=1
        if 1/q>h*(1-r)+1:
            bad+=1
assert bad>0
# Check the complete coefficient vector, independently of any lag data.
for r in range(1,53):
    a=[F(1,2*r) for i in range(r)]
    a[0]+=F(1,2)
    p=[F(0)]*r
    for i in range(r):
        for j in range(r):
            p[abs(i-j)]+=2*a[i]/r-F(1,r*r)
    assert p==[F(1,r)]*r
    anchors+=1
print(json.dumps(dict(square_cases=scalar,anchors=anchors,failed_cutoff_controls=bad),sort_keys=True))
