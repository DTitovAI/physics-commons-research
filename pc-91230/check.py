from math import comb
from fractions import Fraction as Q
from itertools import combinations_with_replacement as rows
from collections import Counter
def ctrl(j,k):
 a=720*sum(Q(comb(j,r),comb(4,r)) for r in range(k+2))/((k+1)*(k+2))
 assert a.denominator==1
 return a.numerator
RAD=1<<128
T=RAD
X=T**5
def unpack(P):
 out=[]
 for i in range(9):
  poly=[]
  for j in range(5):
   r=(P+RAD//2)%RAD-RAD//2
   P=(P-r)//RAD
   poly.append(r)
  out.append(poly)
 assert P==0
 return out
def vectors():
 out=[]
 for i in range(5):
  for j in range(5):
   w=1+T
   a,b,p,q=[(-1)**k*ctrl(i,k)+X**(k+1)*ctrl(j,k) for k in range(4)]
   v=X*ctrl(j,0)
   out.append([a,1440*w+v-ctrl(i,0),1440*w+2*v,a*w+b,b*w+p,p*w+q,a*w**3+3*b*w**2+3*p*w+q])
 return out
def coeffs():
 vec=vectors()
 D={}
 for i,j in rows(range(25),2):
  a,h,g,w,x,y,z=vec[i];A,H,G,W,X,Y,Z=vec[j]
  D[i,j]=a*A,h*H,g*G,w*Z+W*z,y*W+Y*w-2*x*X
 for i,j,k,l in rows(range(25),4):
  left=right=zero=0
  for p,q in (((i,j),(k,l)),((i,k),(j,l)),((i,l),(j,k))):
   a,b,d,u,v=D[p];f,g,h,w,x=D[q]
   left+=a*w+f*u; right+=b*x+g*v;zero+=d*x+h*v
  yield (i,j,k,l),left,right,zero

def mul(a,b):
 c=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):
   c[i+j]+=x*y
 return c
def sub(a,b):
 return [x-y for x,y in zip(a,b)]
def derivative(a):
 return [i*x for i,x in enumerate(a) if i]
def at(a,x):
 v=0
 for f in a[::-1]:v=v*x+f
 return v
def divides(a,b):
 a=list(map(Q,a))
 while len(a)>=len(b):
  q=a[-1]/b[-1]
  for j,v in enumerate(b):a[len(a)-len(b)+j]-=v*q
  assert a.pop()==0
 assert not any(a)
def small(special):
 # t=u/(1+u), A(t)=numerator/denominator
 def lift(v):
  return [sum(comb(4-j,i-j)*v[j] for j in range(i+1)) for i in range(5)]
 N=lift([43,92,62,20,3])
 D=lift([16,20,14,8,2])
 L0,R0=special[0]
 assert sub(mul(sub(N,D),L0),mul(D,[3*x for x in R0]))==[0]*9
 G=sub(mul(derivative(N),D),mul(N,derivative(D)))
 # D1 vanishes at the optimizer. Use the quintic after substitution.
 g=[sum(comb(5-j,i-j)*v for j,v in enumerate([-51,-48,26,60,29,4][:i+1])) for i in range(6)]
 divides(G,g)
 L1,R1=special[1]
 divides(sub(mul(sub(N,D),L1),mul(D,[3*x for x in R1])),g)
 a,b=Q(136,10),Q(137,10)
 assert at(g,a)<0<at(g,b)
 for _ in range(28):
  c=(a+b)/2
  if at(g,c)<0:a=c
  else:b=c
 assert Q(366978,100000)<at(N,a)/at(D,b)<at(N,b)/at(D,a)<Q(366979,100000)
 # Interval coefficients for 3 D0 D2 - 2 D1^2
 def box(pair):
  L,R=pair
  assert min(L)>0
  return [(266978*x-300000*y,266979*x-300000*y) for x,y in zip(L,R)]
 A,B,C=map(box,special)
 low=[0]*9
 high=[0]*9
 for i in range(5):
  for j in range(5):
   f=[x*y for x in A[i] for y in C[j]]
   h=[x*y for x in B[i] for y in B[j]]
   low[i+j]+=3*min(f)-2*max(h)
   high[i+j]+=3*max(f)-2*min(h)
 assert all(low[i]>0 for i in range(9) if i!=7) and high[7]<0
 print("Triangle identity, optimizer, mixed zero, determinant signs +++++++-+ verified")
def main():
 assert __debug__
 special=[None]*3
 counts=Counter()
 for keys,L,R,Z in coeffs():
  counts["sets"]+=1
  l=tuple(i//5 for i in keys)
  if l in [(0,0,0,0),(0,0,0,4),(0,0,4,4)]:
   j=l.count(4)
   row=(unpack(L)[0],unpack(R)[0])
   assert special[j] in (None,row)
   special[j]=row
  # Replacing beta by a lower bound requires L>=0.
  assert all(min(p)>=0 for p in unpack(L))
  r=unpack(266978*L-300000*R)
  if l in [(0,0,0,0),(0,0,0,4),(0,0,4,4)]:
   if l.count(4)==2:assert min(r[0])>=0
   r[0]=[0]*5
   counts["special"]+=1
  assert all(min(p)>=0 for p in r)
  z=unpack(366978*L-300000*Z)
  if z[6][2]<0:
   assert z[6][2]**2<=4*z[5][3]*z[7][1]
   z[6][2]=0
   counts["paired"]+=1
  assert all(min(p)>=0 for p in z)
 assert counts["sets"]==20475
 print("Polarization",dict(counts))
 small(special)
if __name__=='__main__':main()
