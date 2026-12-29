"""Exact identities for the new fixed-row obstruction. Python standard library."""
from fractions import Fraction as F
from itertools import product
if not __debug__: raise RuntimeError('assertions required')
# Independence of fourth-root phases. The two surviving contractions
# have their common diagonal counted once.
for i,j,k,l in product(range(3),repeat=4):
    survives=all(((i==r)-(j==r)-(k==r)+(l==r))%4==0 for r in range(3))
    assert survives==((i==j and k==l) or (i==k and j==l))
# The exact rational point 4/5 lies above the splitting cutoff but below the APPT cutoff.
t=F(4,5)
assert 1-4*t/3<0 and (1+t/2)**2<2
# Check the budget equivalence for all 1/32 grid points. This supplements the analytic proof.
for i in range(33):
    for j in range(33-i):
        p=[F(i,32),F(j,32),F(32-i-j,32)]
        for t in (F(0),F(1,2),F(3,4)):
            D=[1-t+2*t*u for u in p]
            assert sum(t*u/v for u,v in zip(p,D))<=1
            for k in range(3):
                budget=sum(t*p[h]*D[k]/D[h] for h in range(3) if k!=h)
                assert budget<=1-t+t*p[k]
print("81 phase contractions, obstruction at 4/5 and 561 probability triples checked.")
