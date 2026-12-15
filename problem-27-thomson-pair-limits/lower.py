"""Exact verification, no floating point in the test."""
from flint import fmpz_poly as F
from math import comb
from pathlib import Path
import json
def positive(a):
 d=a.degree()
 one=F([1,1])
 def rec(f,h):
  c=f.coeffs()
  assert h<40 and c[0]>0 and len(c)==d+1
  if min(F(c[::-1])(one).coeffs())>0:
   return 1,h
  g=F([v<<(d-i) for i,v in enumerate(c)])
  i,r=rec(g,h+1)
  j,s=rec(g(one),h+1)
  return i+j,max(r,s)
 return rec(a,0)
def verify(n,a):
 D=10**13
 assert all(type(v) is int for v in a) and min(a[1:])>=0
 q=[D]+[0]*(2*len(a)-1)
 for l,v in enumerate(a):
  for j in range(l+1):
   q[2*j+1]-=2*(-1)**j*v*comb(l,j)*comb(l+j,j)
 leaves,depth=positive(F(q))
 m=n*(n*a[0]-sum(a))
 # Exact comparison (n^2 - 2*bound) / n^(3/2) < 1.1061
 assert (n*n*D-m)**2*10000**2 < 11061**2*D**2*n**3
 micro=m//(2*10**7)
 print(n,len(a)-1,leaves,depth,'%d.%06d'%divmod(micro,10**6),flush=True)
if __name__=='__main__':
 assert __debug__
 data=json.loads(Path(__file__).with_name("minorants.json").read_text())
 assert list(map(int,data))==[532,743,752,812,912,972,1382,2000,2832,4352]
 for key,a in data.items():verify(int(key),a)
