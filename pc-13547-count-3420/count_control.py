"""Finite checks for the counting convention in Appendix B. Python 3."""
from itertools import product
from math import comb
assert __debug__
# A single-site pair of Pauli labels has 16 possibilities, one inactive.
for n in range(1,5):
    counts=[0]*(n+1)
    for row in product(range(16),repeat=n):
        counts[sum(z!=0 for z in row)]+=1
    for s in range(0,6):
        upper=sum(comb(n,j)*16**j for j in range(min(n,s)+1))
        exact=sum(comb(n,j)*15**j for j in range(min(n,s)+1))
        assert exact==sum(counts[:s+1])<=upper
print('All ordered pairs for n=1..4 and support limits 0..5 satisfy the stated bound per center.')
