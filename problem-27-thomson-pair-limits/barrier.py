"""A dual distribution with infinitely many moment inequalities.
Integer verification via bounded-residual Legendre recurrence."""
import json
from fractions import Fraction as F
from pathlib import Path
def run():
 assert __debug__
 r,m=json.loads(Path(__file__).with_name('measure.json').read_text())
 assert all(type(v) is int for v in r+m)
 assert len(r)==len(m)+1 and r[0]==0 and r[-1]==2000000
 assert all(a<b for a,b in zip(r,r[1:]))
 assert min(m)>=0 and sum(m)==971*10**12
 n=972
 U=sum(F(n*h,10**6*(a+b)) for a,b,h in zip(r,r[1:],m))
 print("upper cap, rounded up to 1e-6:",-((-U*10**6)//1),"/ 1000000")
 assert U<F(455635619,1000)
 y=[F(2*h,b*b-a*a) for a,b,h in zip(r,r[1:],m)]
 V=sum(abs(a-b) for a,b in zip(y,y[1:]))
 L=10000
 assert 16*V*V<9*L*(L+2)**2
 # Scale C for density jumps, S for P_l, D for t=1-r^2/2.
 C=10**16
 S=10**24
 D=2*10**12
 v=[0]*(L+1)
 for h,f,g in zip(r[1:-1],y,y[1:]):
  R=D-h*h
  assert R**2*10000<=9999*D**2
  jump=round(C*(f-g))
  if jump==0:continue
  a=S
  b=R*(S//D)
  for l in range(1,L+1):
   c=((2*l+1)*R*b-l*D*a)//((l+1)*D)
   v[l]+=jump*(a-c)
   a,b=b,c
 # Absolute error after dividing by C*S*(2*l+1).
 err=F(len(m),C)+(V+F(len(m),C))*F(200*(L+1),S)
 assert err<F(1,10**10)
 assert min((C*S*(2*l+1)+v[l])*10**9-C*S*(2*l+1) for l in range(1,L+1))>0
 print("mass 971, positive slacks through",L,"and analytic tail verified")
if __name__=='__main__':run()
