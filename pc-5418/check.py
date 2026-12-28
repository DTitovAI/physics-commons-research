"""Algebra checks for the radial uniqueness argument, using Python rationals."""
from fractions import Fraction as Q
from collections import Counter
def paired(d):
 # Exponents in exterior reversal: degree k maps to d-2-k.
 a=Counter()
 b=Counter()
 for k,c in ((4,1),(2,-1)):
  a[k]+=c
  a[d-2-k]+=c
 for k,c in ((2,1),(4,-1)):
  b[k+d-8]+=c
  b[k]-=c
 return {i:c for i,c in a.items() if c},{i:c for i,c in b.items() if c}
def cell(m,L):
 # squared derivative ratio of a nonconstant mode, divided by pi^2
 return (2*m/L)**2
def trial(t):
 return (t*t-1)*(t*t-Q(1,9))**2
def run():
 assert __debug__
 for d in range(1,101):
  a,b=paired(d)
  assert a==b
  for x in [Q(1,100),Q(1,3),Q(2,3),Q(99,100)]:
   v=sum(c*x**i for i,c in a.items())
   assert (v>0)-(v<0)==(8>d)-(8<d)
  r=Q(1,3)
  assert trial(r)+r**(d-2)*trial(-1/r)>0
 for n in range(1,17):
  L=Q(n,8)
  for m in range(1,50):
   assert cell(m,L)>=1
   assert (cell(m,L)==1)==(m==1 and L==2)
 for j in range(-50,51):
  if j in (-1,0):continue
  for k in range(1,20):
   t=Q(k,20)
   assert t*abs(j+1)+(1-t)*abs(j)==abs(t+j)
 print("Exact exponent, sign and order-three obstruction checks, d=1..100")
 print("Cell frequency and two-translate coefficient checks passed")
if __name__=='__main__':run()
