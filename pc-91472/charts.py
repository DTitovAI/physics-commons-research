"""Symbolic construction of the coefficient charts. All arrays have dtype object."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb,lcm
import numpy as np
import sympy as s

t,x,y,z=s.symbols('t x y z')
I=1+2*x*t+t**2
J=2+(6*x-y)*t+(6*x-z)*t**2+2*t**3
def der(u):return s.diff(u,t)
L=4*I**3-J**2
D=2*I*der(J)-3*J*der(I)
R=s.Poly(s.expand(D*(9*I*der(I)**2-der(J)**2-3*der(der(L)))+3*der(L)*der(D)),t)

m,a,b,h=s.symbols('m a b h')
d=1-m*m
M=m*(1+a)+b*(1-a)
X=d+3*m*M+6*a*d
Y=27*(4*a*d+M*M)
Z=108*a
def sub(p):
 return s.Poly(sum(co*X**i*Y**j*Z**k*d**(5-i-j-k) for (i,j,k),co in s.Poly(p,x,y,z).terms()),m,a,b)
res=[sub(p)for p in reversed(R.all_coeffs())]

@lru_cache(None)
def get():
 arr=np.zeros((11,8,8,7),dtype=object)
 for j,p in enumerate(res):
  for k,v in p.terms():
   assert not v%13122
   arr[(*k,j)]=int(v//13122)
 return arr

def transform(A,M,axis):
 B=np.moveaxis(A,axis,-1)
 return np.moveaxis(B@M.T,-1,axis)

def controls(A):
 # multiply by common positive integer so all entries are integers
 n=lcm(*(int(x.denominator) for x in A.flat))
 Z=np.array([int(x*n) for x in A.flat],dtype=object).reshape(A.shape)
 for i in range(3):
  w=Z.shape[i]-1
  D=lcm(*(comb(w,k) for k in range(w+1)))
  M=np.array([[comb(j,k)*(D//comb(w,k)) for k in range(w+1)] for j in range(w+1)],dtype=object)
  Z=transform(Z,M,i)
 return Z

# affine substitutions on one variable of a power-basis tensor
def affine(A,i,c,h):
 n=A.shape[i]-1
 return transform(A,np.array([[comb(j,k)*c**(j-k)*h**k if j>=k else 0 for j in range(n+1)] for k in range(n+1)],dtype=object),i)
def bias(A,i,j,c): # x_i <- x_i+c*x_j
 shape=list(A.shape);shape[j]+=shape[i]-1
 R=np.zeros(shape,dtype=object)
 for k in np.ndindex(A.shape):
  if not A[k]:continue
  for f in range(k[i]+1):
   l=list(k);l[i]-=f;l[j]+=f
   R[tuple(l)]+=A[k]*comb(k[i],f)*c**f
 return R
def move(A,i,j,f=1): # x_i <- x_i * x_j**f. f>=0
 shape=list(A.shape);shape[j]+=f*(shape[i]-1)
 R=np.zeros(shape,dtype=object)
 for k in np.ndindex(A.shape):
  l=list(k);l[j]+=k[i]*f;R[tuple(l)]=A[k]
 return R
def trim(A):
 ids=np.where(A!=0)
 return A[tuple(slice(min(x),max(x)+1) if j<3 else slice(None) for j,x in enumerate(ids))]
def dom(A,i,a,h):return affine(A,i,Q(a),Q(h))
def top(j):
 A=affine(affine(get(),1,1,-1),3,1,1) # H=1+t
 if j==0: # m = s; 1-a=v*s^2
  A=trim(move(move(A,1,0,2),3,0))
 else: # m=v*s, 1-a=s²
  A=trim(move(move(move0(A,1),0,1),3,1))
 A=dom(affine(A,2,-1,2),j,0,Q(1,2))
 return A
def move0(A,j):
 shp=list(A.shape);shp[j]=2*shp[j]-1
 R=np.zeros(shp,dtype=object);sl=[slice(None)]*4;sl[j]=slice(None,None,2)
 R[tuple(sl)]=A
 return R
def lower(j):
 # m=1-s; b=-m +/- w; a=a; cover w=2v>=0, w=-sv<=0
 A=affine(bias(get(),2,0,-1),0,1,-1)
 if j<3:A=affine(A,2,0,-1)
 if j<3 or j>=6:
  # w=sv; a=su for s maximum. split v^2:u. or v and u together
  A=trim(move(move(A,2,0),1,0))
  if j%3==0:A=trim(move(A,1,2,2))
  if j%3==1:A=trim(move(move0(A,1),2,1))

 else:
  if j==3: # w max, w<=1 
   A=trim(move(move(A,0,2),1,2))
  if j==4: # a max
   A=trim(move(move(A,0,1),2,1))
  if j==5:A=dom(A,2,1,1)
 return A

# Low negative-w transition

def times(A,p):
 n=[max(e[i]for e in p)+k for i,k in enumerate(A.shape)]
 B=np.zeros(n,dtype=object)
 for e,coef in p.items():B[tuple(slice(x,x+y)for x,y in zip(e,A.shape))]+=A*coef
 return B
def exact():
 A=lower(0)

 a,b,c,d,e,f,g=[A[...,k] for k in range(7)]
 assert not a[:2].any()and not b[:1].any()
 a=np.roll(a,-2,axis=0);b=np.roll(b,-1,axis=0)
 v=2*c-b
 assert not v[0].any()
 l={(0,3,4):-120,(0,2,3):180,(0,2,2):-328,(0,1,2):-90,(0,1,1):176,(0,1,0):-112,(0,0,1):15,(0,0,0):-6}
 h={(0,2,2):32,(0,1,1):-32,(0,1,0):64,(0,0,0):8}
 x=times(np.roll(v,-1,axis=0)-3*d,h)
 y=times(b,l)
 Y=y.copy();Y.fill(0);Y[:,:x.shape[1],:x.shape[2]]=x
 F=Y-y;assert not F[0].any()
 F=np.roll(F,-1,axis=0)

 K=np.zeros_like(F)
 for e0,co in h.items():K[e0]+=co
 for e0,co in l.items():K[(1,*e0[1:])]+=co
 # combine to same degrees
 U=np.zeros(F.shape+(9,),dtype=object)
 for i,p in enumerate([a,b,c,d,e,f,g,K,F]):
  U[:p.shape[0],:p.shape[1],:p.shape[2],i]=p
 return U

def block(j):
 if j in ['t0','t1']:return dom(top(int(j[1])),int(j[1]),0,Q(1,4))
 if j=='mid':return dom(affine(get(),2,-1,2),1,Q(1,8),Q(55,64))
 if j=='high':return dom(dom(affine(get(),2,-1,2),0,Q(1,8),Q(7,8)),1,Q(63,64),Q(1,64))
 if j=='0':return exact()
 if j=='8': # negative w; a>=s
  A=affine(bias(get(),2,0,-1),0,1,-1)
  A=affine(A,2,0,-1)
  return dom(trim(move(move(A,2,0),0,1)),1,0,Q(1,8))
 A=lower(int(j))
 if j=='4' or j=='5':A=dom(A,1,0,Q(1,8))
 return A

def cell(j):
 if j[0]=='6':
  i=int(j[1])
  return dom(lower(6),i,0,Q(3,4) if i==2 else Q(1,2))
 if j=='0':return dom(block(j),1,0,Q(1,4))
 if j[0]=='1':
  A=dom(block('1'),2,0,2)
  return dom(A,int(j[1]),0,Q(1,2))
 if j[0]=='7' or j[0]=='3':
  A=block(j[0]);i=int(j[1]);return dom(A,i,0,Q(1,2) if i!=2 else Q(1,4))
 return block(j)
