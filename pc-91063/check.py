"""Interval cover for 22 equal visits. Pure Python, run without -O."""
from pathlib import Path
from fractions import Fraction as Q
from math import comb,factorial,isqrt
from functools import lru_cache
from bisect import bisect_left,bisect_right
import sys
assert __debug__
root=Path(__file__).resolve().parent
def test(x):
 # T_i, T'_i, T''_i at x
 r=[(1,0,0),(x,1,0)]
 for i in range(2,12):
  a,b,c=r[-1]
  d,e,f=r[-2]
  r.append((2*x*a-d,2*a+2*x*b-e,4*b+2*x*c-f))
 p=[[r[11-i][j]*(((-1)**i)*(24*factorial(10)//factorial(i))) for i in range(11)]+[0] for j in range(3)]
 p[0][9]-=12;p[0][11]-=1
 L=[0]*23
 for i in range(12):
  for j in range(12):L[i+j]+=p[1][i]*p[1][j]-p[0][i]*p[2][j]
 return L
def bern(L,a,b):
 # negative on [a,b]
 h=b-a
 n=len(L)-1
 t=[sum(L[j]*comb(j,i)*a**(j-i) for j in range(i,n+1))*h**i for i in range(n+1)]
 return max(sum(t[i]*Q(comb(k,i),comb(n,i)) for i in range(k+1)) for k in range(n+1))<0
H=2**30                # units per turn
S=10**24
R=isqrt(12*S*S)
PI=3141592653589793238462643
ERR=100
M=24*factorial(10)
KK=[M*(-1)**i//factorial(i) for i in range(11)]
def pi_test():
 def atan(q):
  s=sum(Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(24))
  return s,s+Q(1,49*q**49)
 a,b=atan(5); c,d=atan(239)
 assert PI<(16*a-4*d)*S<(16*b-4*c)*S<PI+1

@lru_cache(160000)
def cosine(i):
 # absolute error < ERR at scale S
 j=i%H
 j=min(j,H-j)
 sg=1
 if j>H//4:sg=-1;j=H//2-j
 u=2*PI*j//H
 w=u*u//S
 f=S
 for k in range(32,0,-2):
  f=S-(f*w)//(S*k*(k-1))
 return sg*f
def sine(i):return cosine(i-H//4)

def sign_test(mode,L,U,D):
 # parameter between L/D and U/D
 if mode==0:
  m=L+U;r=U-L
  co=[[comb(j,k)*m**(j-k)*r**k*(2*D)**(11-j) if j>=k else 0
       for j in range(12)] for k in range(12)]
  err=ERR*sum(abs(KK[j])*(2*U)**j*(2*D)**(11-j) for j in range(11))
  def sign(i):
   v=[a*cosine((11-j)*i) for j,a in enumerate(KK)]+[-S]
   v[9]-=12*S
   z=[sum(x*y for x,y in zip(v[k:],row[k:])) for k,row in enumerate(co)]
   e=err+sum(abs(x) for x in z[1:])
   return int(z[0]>e)-int(z[0]<-e)
 else:
  # p^2=12. r_j = floor-scaled p^j, with error <=12^(j//2)
  q=[12**(j//2) for j in range(11)]
  co=[a*w*(R if j%2 else S) for j,(a,w) in enumerate(zip(KK,q))]
  err=2*D*S*((ERR+5)*sum(abs(a)*w*4 for a,w in zip(KK,q))+24*q[9])
  def sign(i):
   a=sum(x*cosine((11-j)*i) for j,x in enumerate(co))-24*q[9]*R*S
   b=sum(x*sine((11-j)*i) for j,x in enumerate(co))
   if mode==2:a,b=b,a
   u,v=D*a+L*b,D*a+U*b
   return int(min(u,v)>err)-int(max(u,v)<-err)
 return sign

def variations(x,l,u):
 # Taylor coefficients of T_j(x+X)
 rows=[[1],[x,1]]
 for _ in range(2,12):
  a,b=rows[-1],rows[-2]
  rows.append([2*x*q+2*r-s for q,r,s in zip(a+[0],[0]+a,b+[0,0])])
 signs=[]
 for i in range(12):
  v=[KK[j]*(rows[11-j][i] if 11-j>=i else 0) for j in range(11)]+[0]
  if i==0:v[9]-=12;v[11]-=1
  if bern(v,l,u):signs.append(-1)
  else:
   assert bern([-q for q in v],l,u)
   signs.append(1)
 return sum(a!=b for a,b in zip(signs,signs[1:]))

def valid(mode,L,U,D,box,sign=None):
 if sign is None:sign=sign_test(mode,L,U,D)
 if not (len(box)==22 if mode else len(box) in (11,10)):return False
 if any(a>=b or 5*(b-a)>=H-5 for a,b in box):return False
 if any(u[1]>=v[0] for u,v in zip(box,box[1:])):return False
 if box[-1][1]>=box[0][0]+H:return False
 if mode==0 and (box[0][0]<=0 or box[-1][1]>=H//2):return False
 for j,(a,b) in enumerate(box):
  if mode==0 and len(box)==10 and j==2:continue
  if sign(a)*sign(b)!=-1:return False
 if mode==0 and len(box)==10:
  # Exact Descartes counts on the two sides of the collision
  u,v=Q(8185,10000),Q(819,1000)
  a,b=box[2]
  if not (cosine(a)-ERR>S*v and cosine(b)+ERR<S*u):return False
  if variations(u,Q(L,D),Q(U,D))-variations(v,Q(L,D),Q(U,D)) != 2:return False
 return True

def allroots(mode,box):
 if mode:return box
 if len(box)==10:box=box[:2]+[box[2]]+box[2:]
 return [(-b,-a) for a,b in box[::-1]]+box

def masks(vs):
 # All subset sums, column by column
 values=[[0] for j in range(8)]
 for v in vs:
  for a,b in zip(values,v):a.extend([x+b for x in a])
 return values

def intersects(vs,wanted,error):
 # Meet in the middle. A bit for each subset in the larger half.
 n=len(vs)//2
 a=masks(vs[:n]);b=masks(vs[n:])
 h=(1<<len(b[0]))-1
 live=[h]*len(a[0])
 for i in range(8):
  t=sorted(enumerate(b[i]),key=lambda p:p[1])
  mask=[0]
  for j,_ in t:mask.append(mask[-1]|(1<<j))
  u=[x for j,x in t]
  c,d=wanted[i]-error[i],wanted[i]+error[i]
  for j,z in enumerate(a[i]):
   if live[j]:
    live[j]&=mask[bisect_right(u,d-z)]^mask[bisect_left(u,c-z)]
  if not any(live):return False
 return True

def exclude(roots):
 # Try every first visit. Only a second copy one turn later is possible.
 assert len(roots)==22
 assert all(u==v or u[1]<v[0] for u,v in zip(roots,roots[1:]))
 assert roots[-1][1]<roots[0][0]+H
 ms=[(a+b)//2 for a,b in roots]
 es=[b-m for m,(a,b) in zip(ms,roots)]
 ds=[4,5,7,8]
 vec=[[f(k*m) for k in ds for f in (cosine,sine)] for m in ms]
 inc=[[x*H for x in v] for v in vec]
 for start in range(22):
  w=roots[start][0]+4*H//5
  t=[x+H*(j<start)-w for j,x in enumerate(ms)]
  opt=[j for j in range(22) if 5*(roots[j][0]+H*(1+(j<start))-roots[start][1])<=8*H]
  bal=[-sum(x*y for x,y in zip(t,col)) for col in zip(*vec)]
  # For u within e grid units of m use |e^(iu)-e^(im)| <= |u-m|.
  # Each actual centered weight in grid units has modulus <= H.
  err=[sum(es)*S*(1+7*k)+22*H*ERR for k in ds for _ in range(2)]
  if intersects([inc[j] for j in opt],bal,err):return False
 return True

def main():
 if not __debug__:raise RuntimeError("This verifier needs assertions enabled.")
 pi_test()
 stop=Q(476231,100000)
 last=stop;high=0
 for row in (root/'high.txt').read_text().splitlines():
  a,b,x=map(Q,row.split())
  assert a==last and a<b and bern(test(x),a,b)
  last=b;high+=1
 assert last==Q(57,5)
 print('Laguerre exclusions:',high,flush=True)
 done=[Q(0)]*3;counts=[0]*3;special=0
 for row in (root/'cells.txt').read_text().splitlines():
  mode,L,U,D,*v=map(int,row.split())
  assert 0<=mode<=2 and 0<=L<U and D>0 and len(v)%2==0
  assert Q(L,D)==done[mode]
  box=list(zip(v[::2],v[1::2]))
  assert valid(mode,L,U,D,box)
  assert exclude(allroots(mode,box))
  done[mode]=Q(U,D);counts[mode]+=1
  special+=int(len(box)==10)
 assert done==[stop,1,1]
 print('Parameter cells (real, chart 1, chart 2):',*counts)
 print('Cells using Descartes counts:',special)
 print('First-visit choices excluded:',22*sum(counts))
if __name__=='__main__':main()
