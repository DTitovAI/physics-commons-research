"""Verify the time obstruction. Needs only python-flint, no optimizer."""
from flint import arb as R,acb as C,ctx
from functools import lru_cache
from math import comb, prod
from pathlib import Path
import json
if not __debug__:raise RuntimeError("enable assertions")
ctx.prec=180
pi=R.pi()
s=R(2863)/400
n=88
J=18
scale=10**12
err=list(map(R,['5.1e-11','1.5e-9','1.001e-5','1.001e-5','0','1.5e-9',
                '5.1e-11','2.1e-9','1.001e-5','1.001e-5','1.e-5','2.1e-9']))
def basis(y,d):
 sn,cs=y.sin(),y.cos()
 trig=(sn,cs,-sn,-cs)
 def direct(k):
  sign=(-1 if k%2 else 1)
  r=y-pi*k
  val=R(0)
  for i in range(d+1):val=(sign*trig[i]-i*val)/r
  return val
 cols=[direct(0)]+[direct(k)+direct(-k) for k in range(1,n+1)]
 def moment(j,absolute):
  p=2*j+1
  v=sum(comb(d,a)*prod(range(p-a+1,p+1))*y**(p-a)*
      (1 if absolute else trig[d-a]) for a in range(min(d,p)+1))
  return 2*v/((pi*n)**p*pi*p)
 cols.extend(moment(j,False) for j in range(J))
 assert y>0 and y<pi*(n//2)
 ratio=(y/(pi*n))**2*(1+R(2)/(2*J+1-d))**d
 assert ratio<R('0.5')
 return cols,2*moment(J,True)
bases=[[basis(y,d) for d in range(4)] for y in (s,s*R(2).sqrt())]
@lru_cache(None)
def side(p,q):
 assert type(p)==type(q)==int and q>0 and 0<p<(n//2)*q and p%q
 return basis(pi*p/q,0)
def phase(node):
 p,b=node['x']
 assert type(p)==type(b)==int and 0<=b<=40 and 0<=p<=2**b
 return pi*p/(2**b)
def evaluate(node):
 th=phase(node)
 assert len(node['l'])==12 and all(type(x)==int for x in node['l'])
 w=[R(v)/scale for v in node['l']]
 low=w[0]+w[6]-sum(e*abs(u) for e,u in zip(err,w))
 blocks=[]
 length=n+1+J
 for block,a in zip(bases,[0,6]):
  sub=[C(0)]*length
  for d,(base,tail) in enumerate(block):
   v=C(w[a+d],-w[a+4+d] if d<2 else 0)
   low-=abs(v)*tail
   sub=[t+v*b for t,b in zip(sub,base)]
  blocks.append(sub)
 extra=[C(0)]*length
 for j,m,x,y in node['g']:
  assert type(x)==type(y)==int
  z=C(R(x)/scale,R(y)/scale)
  base,tail=side(j,m)
  low-=abs(z)*(1+tail)
  extra=[t+z*b for t,b in zip(extra,base)]
 A,B=blocks
 u=C(0,-th).exp()
 col=[u*a-u*u*b+t for a,b,t in zip(A,B,extra)]
 return (th,low-col[0].real-sum(abs(x) for x in col[1:]),A,B)
def bridge(left,right):
 x,l,A,B=left
 y,r,U,V=right
 h=y-x
 assert h>0
 def larger(a,b):return (a+b+abs(a-b))/2
 res=R(0)
 for a,b,c,d in zip(A,B,U,V):
  res+=h*h/8*(larger(abs(a),abs(c))+4*larger(abs(b),abs(d)))+h/4*(abs(c-a)+2*abs(d-b))
 return (l+r-abs(l-r))/2-res
def main():
 nodes=json.loads(Path(__file__).with_name('dual.json').read_text())
 assert nodes[0]['x']==[0,0] and nodes[-1]['x']==[1,0]
 out=[evaluate(z) for z in nodes]
 margins=[bridge(a,b) for a,b in zip(out,out[1:])]
 assert len(margins)>0 and all(x>0 for x in margins)
 print('T = 14.315, phase interval [0, pi], certified subintervals',len(margins))
 print('smallest certified margin, rounded down',int((min(x.lower() for x in margins)*10**10).floor().unique_fmpz()),'x 10^-10')
 print('PASS. No admissible pulse with duration <= 14.315.')
if __name__=='__main__':main()
