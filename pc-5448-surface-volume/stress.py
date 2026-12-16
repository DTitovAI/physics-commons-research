"""Limits and adverse examples for the auxiliary arguments."""
if not __debug__: raise RuntimeError("Enable assertions")
from collections import deque
from itertools import product
# Check a barrier consisting of isolated diagonal bad sites.
b={(i,i) for i in range(15)}
seen={(0,14)}
q=deque(seen)
while q:
   i,j=q.popleft()
   for v in [(i+1,j),(i-1,j),(i,j-1),(i,j+1)]:
       if min(v)>=0 and max(v)<15 and v not in seen|b:
           q.append(v);seen.add(v)
assert (14,0) not in seen and len(seen)==105
print('15x15 diagonal cut separates two sets of size',len(seen),'despite singleton face clusters.')
# Re-evaluate volume expansion using all disjoint clusters in a finite Bernoulli box.
v=list(product(range(3),repeat=2))
def parts(s,star):
   s=set(s)
   while s:
       hit={s.pop()}
       while True:
           fresh={y for y in s if any((max if star else sum)(abs(a-b) for a,b in zip(x,y))==1 for x in hit)}
           if not fresh: break
           hit|=fresh;s-=fresh
       yield frozenset(hit)
from math import exp,log
for p in (0.0001,0.02,0.13):
   rhs=0
   lhs=0
   for bits in product(range(2),repeat=9):
       A={y for y,b in zip(v,bits) if b}
       def volume(B):
           return len(B)+int((1,1) not in B and {(0,1),(1,0),(2,1),(1,2)}<=B)
       sets=list(parts(A,True))
       lhs+=p**len(A)*(1-p)**(9-len(A))*exp(sum(volume(c) for c in sets)/3)
       if len(sets)==1:rhs+=p**len(A)*(exp(volume(A)/3)-1)
   assert log(lhs)<=rhs
print('3x3 exponential moment bound tested at three intensities over all 512 patterns.')
