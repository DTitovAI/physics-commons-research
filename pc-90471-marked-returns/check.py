"""Rational Perron bracket and a second evaluation by summing all local orders."""
from itertools import permutations, product
from fractions import Fraction as F
from collections import Counter
from math import sqrt, prod
lo,hi=F(1414213562373095,10**15),F(1414213562373096,10**15)
assert lo*lo<2<hi*hi
def delta(r,s):
    b=(1+s/2)/(r-1-s)
    c=(F(1,2)+s/3+(1+s)*b/2)/r
    return 1+b+s*c-r
assert delta(F(713880,200000),lo)>0 and delta(F(713882,200000),hi)<0
print("2 rho in (7.13880,7.13882)")
# k exponential increments give k+1 levels, one fixed at zero.
# Sum over level orders with that translation fixed. Each gap integral
# is reciprocal to the number of vertical intervals covering the gap.
def orders(k):
    sums=Counter()
    for times in permutations(range(k+1)):
        intervals=[range(min(a,b),max(a,b)) for a,b in zip(times,times[1:])]
        if times[1]>times[0]:continue
        turns=sum((a<b)!=(b<c) for a,b,c in zip(times,times[1:],times[2:]))
        choices=1
        for i in range(1,k):
            if i==k-1:
                ok=times[i+1] not in intervals[i-1] and times[i+1]!=intervals[i-1].stop
            else:
                ok=not set(intervals[i-1]).intersection(intervals[i+1])
            choices*=1+int(ok)
        gaps=prod(sum(a in g for g in intervals) for a in range(k))
        sums[turns]+=F(choices,gaps)
    return sums
for k in range(1,8):
    # Polynomial coefficients by degree in the turn weight.
    row={(1,0):F(1)}
    entries=[(0,0,0,1),(0,1,0,1),(0,2,1,1),(1,0,0,1),(1,0,1,F(1,2)),
             (1,1,0,1),(1,1,1,1),(2,0,0,F(1,2)),(2,0,1,F(1,3)),
             (2,1,0,F(1,2)),(2,1,1,F(1,2))]
    for _ in range(k-1):
        nxt=Counter()
        for (a,j),x in row.items():
            for b,c,i,y in entries:
                if b==a:nxt[c,i+j]+=x*y
        row=nxt
    coeff=Counter()
    for (a,j),x in row.items():coeff[j]+=x*(F(1,2) if a==2 else 1)
    assert orders(k)==coeff
    print("k",k,"order integration agrees for all",k,"coefficients")
