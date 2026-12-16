"""Limits and adverse examples for the auxiliary arguments."""
if not __debug__: raise RuntimeError("Enable assertions")
from fractions import Fraction as F
# The uncentred background N*u^2 misses an order-K^2 term.
# Unit plateau of a test potential, support of v_j in plateau, mean squared u elsewhere.
for L in (16,32,64,128,256):
   K=L**3
   N=L**4
   n=F(2,5)*K
   assert N>=16*K
   print('L',L,'mean excitation count',n,'ratio K^2/(NL)',F(K*K,N*L),'ratio KL/(NL)',F(K,N))
# Conditional singleton control with flat law and a non-zero mean test.
# For zero kinetic energy the variance argument requires integral f=0.
values = [F(1)]*4
gain = sum(t*t for t in values)/4
mean = sum(values)/4
var = sum((t-mean)**2 for t in values)/4
amplitudes = [F(1,2)]*4
cost = sum((u-sum(amplitudes)/4)**2 for u in amplitudes)
assert gain-var>4*cost
print('Nonzero mean constant test violates the zero-cost singleton conclusion.')
# Pair term lower bound at worst allowed occupation
assert 2*(2**0.5)/5*(1-2/16)-2/5>1/16
# Pairs with sqrt(n0(n0-1)) bounded through levels N-2K+2 and N-2K+1.
for m in range(2,100):
   assert (m+2)*(m+1)>m*m
print('Count endpoints and sign checked.')
