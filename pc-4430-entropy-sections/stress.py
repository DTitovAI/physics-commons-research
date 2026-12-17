"""Positive section certificate, an interpolation trap and shell geometry."""
from fractions import Fraction as F
from itertools import product
if not __debug__:raise RuntimeError("enable assertions")
cap={t for t in product(range(3),repeat=4) if any(t)
     and (sum(i*i for i in t[:3])-t[3]**2)%3==0}
assert len(cap)==20
for s,t in product(cap,repeat=2):
 assert (tuple((-a-b)%3 for a,b in zip(s,t)) in cap)==(s==t)
m=81**4
r=20**4
assert (r**3)**50>(2*m*m)**50*2**7
assert m<2**11*r
assert m*r<2**44 and m+44<44000000
assert F(7,50*44000000)>F(3,10**9)
print('20-point cap, 400 midpoint tests passed')
print('fourth power: m =',m,'r =',r,'X > 7/50, P0 < 44, H < 44000000')
print('g(1/1000000) > 3/1000000000')
# A dyadic polygon satisfying the same orders.
ys=[F(1,2**j) for j in range(4,513)]
xs=[j*y/4 for j,y in enumerate(ys,4)]
ms=[(b-a)/(t-s) for a,b,s,t in zip(xs,xs[1:],ys,ys[1:])]
assert all(v==F(j-1,4) for j,v in enumerate(ms,4))
assert all(a<b for a,b in zip(ms,ms[1:]))
print(len(ms),'chords verified, unbounded limiting slope is compatible with flat pieces')
def norm2(v):return sum(a*a for a in v)
checked=0
for x in product(range(-2,3),repeat=3):
 for z in product(range(-2,3),repeat=3):
  u=tuple(F(t,3) for t in x)
  a=norm2([i+j for i,j in zip(z,u)])
  b=norm2([i-j for i,j in zip(z,u)])
  assert (a+b)/2==norm2(z)+norm2(u)
  checked+=1
print(checked,'translated shell identities verified')
