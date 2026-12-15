"""Differentiate the paired rational kernels. Use a single tail moment
with a Cauchy remainder. Read no routines from the primary verifier."""
from flint import arb as A,acb as B,ctx
from pathlib import Path
from math import factorial as fact
import json,sys
if not __debug__:raise RuntimeError('enable assertions')
ctx.prec=208
K=int(sys.argv[1]) if len(sys.argv)>1 else 512
assert K>=256
pi=A.pi()
a=A('7.1575')
x=[a,a*A(2).sqrt()]
m=10**12
def scalar(p):return A(p)/m
def vals(x,d):
 # actual derivatives in slots 0..3
 sn=x.sin()
 cs=x.cos()
 assert x>0 and x<44*pi
 y=[x*sn,sn+x*cs,2*cs-x*sn,-3*sn-x*cs]
 result=[]
 for k in range(K+1):
  t=(x-pi*k)*(x+pi*k)
  factor=1 if k==0 else (-2 if k%2 else 2)
  f=[factor*y[0]/t]
  if d>0:f.append((factor*y[1]-2*x*f[0])/t)
  if d>1:f.append((factor*y[2]-4*x*f[1]-2*f[0])/t)
  if d>2:f.append((factor*y[3]-6*x*f[2]-6*f[1])/t)
  result.append(f[d])
 result.append(y[d]*2/(K*pi*pi))
 er=4*fact(d)*(x+1)**3/(3*pi**4*K**3*(1-((x+1)/(K*pi))**2))
 return result,er
def node(z):
 p,b=z['x'];t=pi*p/2**b
 u=B(t.cos(),-t.sin())
 low=A(0); parts=[]
 for j in range(2):
  w=list(map(scalar,z['l'][j*6:j*6+6]))
  low+=w[0]
  if broader:
   dx=limit*(1 if j==0 else A(2).sqrt())/a
   low-=eta**2/2*abs(w[0])+eta*dx*abs(w[1])+(eta+dx**2)*abs(w[2])+(eta+3*dx)*abs(w[3])+j*eta*abs(w[4])+dx*abs(w[5])
  else:
   h=A('1.52e-9') if j==0 else A('2.15e-9')
   low-=A('5.2e-11')*abs(w[0])+h*(abs(w[1])+abs(w[5]))+A('1.003e-5')*(abs(w[2])+abs(w[3]))+j*A('1.0001e-5')*abs(w[4])
  sub=[B(0)]*(K+2)
  for d in range(4):
   c=B(w[d],-w[4+d] if d<2 else 0)
   v,r=tables[j][d];low-=abs(c)*r
   sub=[g+c*f for g,f in zip(sub,v)]
  parts.append(sub)
 col=[u*(v-u*w) for v,w in zip(*parts)]
 for p,q,r,s in z['g']:
  y=pi*p/q
  c=B(scalar(r),scalar(s))
  X=y*y
  F=2*y*y.sin()
  low-=abs(c)*(1+4*(y+1)**3/(3*pi**4*K**3*(1-((y+1)/(K*pi))**2)))
  col[0]+=c*F/(2*X)
  col[-1]+=c*F/(K*pi*pi)
  h=c*F
  for k in range(1,K+1):col[k]+=h/((X-squares[k])*(-1 if k%2 else 1))
 return t,low-col[0].real-sum(map(abs,col[1:])),parts
def distance(a,b):
 h=b[0]-a[0]
 assert h>0
 pad=A(0)
 for j in [1,2]:
  for v,w in zip(a[2][j-1],b[2][j-1]):
   pad+=(h*j)**2/8*max(abs(v).upper(),abs(w).upper())+h*j/4*abs(v-w)
 return min(a[1].lower(),b[1].lower())-pad
if __name__=='__main__':
 squares=[(pi*j)**2 for j in range(K+1)]
 base=json.loads(Path(__file__).with_name('dual.json').read_text())
 cases=json.loads(Path(__file__).with_name('frontier.json').read_text())
 for area,D,E,data in [('14.315',None,None,base)]+cases:
  broader=D is not None
  a=A(area)/2
  if broader:limit=A(D);eta=A(E)
  tables=[[vals(y,d) for d in range(4)] for y in (a,a*A(2).sqrt())]
  assert data[0]['x']==[0,0] and data[-1]['x']==[1,0]
  out=[node(z) for z in data]
  checks=[distance(i,j) for i,j in zip(out,out[1:])]
  print('area',area,'sensitivity',D or '1e-8','state',E or '1e-5','explicit pairs',K,'subintervals',len(checks),'minimum',min(d.lower() for d in checks).str(10),flush=True)
  assert all(d>0 for d in checks)
 print('PASS with single moment and Cauchy remainder')
