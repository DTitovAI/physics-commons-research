"""Rigorous energy of the submitted dyadic state, separate from the task checker.
No eigenvalue solver, canonicalization or floating-point contraction needed.
Use --split for faster products under classical binary64 matrix multiplication."""
import sys,numpy as np
from pathlib import Path
Q=2**18
S=2**37
J=2**29
K=S//J
def away(a):return a.swapaxes(-1,-2)
def mul(A,B,fast):
 # Q is the scale of A. Keep the scale of B.
 T=int(abs(A).sum(axis=1).max())
 assert T<2**23 and int(abs(B).max())<2**38
 if fast:
  # All dot products of both pieces and all their partial sums
  # are integers of magnitude <= 2^23 * 2^22, well below 2^53.
  F=A.astype(float)
  high=B//65536
  low=B-65536*high
  C=65536*(F@high.astype(float)).astype(np.int64)+(F@low.astype(float)).astype(np.int64)
 else:
  C=A@np.ascontiguousarray(away(B)).swapaxes(-1,-2)
 return (C+Q//2)//Q
def ceil(a,b):return -(-a//b)
def measure(f,fast=False):
 assert __debug__
 order=f['order'].tolist()
 assert sorted(order)==list(range(144))
 edges=[(x*12+y,(x+a)*12+(y+b)) for x in range(12) for y in range(12)
        for a,b in ((1,0),(0,1),(1,1)) if x+a<12 and y+b<12]
 assert len(edges)==385
 nb=[[] for i in order]
 for a,b in edges:
  i=order.index(a);j=order.index(b)
  nb[i].append(j);nb[j].append(i)
 W=np.array([[[S]]],np.int64)
 H=np.zeros((1,1),np.int64)
 frontier=[]
 D=1
 err=eh=0
 count=0
 for j in range(143,-1,-1):
  U=f['A%d'%j]
  assert U.dtype==np.float64 and np.isfinite(U).all() and abs(U).max()<=2
  V=(U*Q).astype(np.int64)
  assert np.array_equal(V/Q,U)
  d,sp,r=V.shape
  assert sp==2 and 1<=d<=256 and r==W.shape[1]
  A,B=V[:,0,:].copy(),V[:,1,:].copy()
  D=max(D,r,d)
  alpha=int(abs(A@A.T+B@B.T).sum(1).max())
  assert alpha<=Q*Q*101//100
  closing=[i for i in frontier if i in nb[j]]
  m=len(closing)
  count+=m
  left=mul(A,W,fast)
  right=mul(B,W,fast)
  def finish(Y,M):return away(mul(Y,away(M),fast))
  P=finish(A,left)
  T=finish(B,right)
  select=[0]+[3*frontier.index(i)+h for i in closing for h in (2,3)]
  X=finish(B,left[select])
  Y=finish(A,right[select])
  inc=np.zeros((d,d),np.int64)
  assert max(int(abs(o).max()) for o in (P,T,X,Y))<2**46
  for t,i in enumerate(closing):
   a=3*frontier.index(i)+1
   inc+=P[a]-T[a]+X[2*t+1]+Y[2*t+1]-X[2*t+2]+Y[2*t+2]
  H=finish(A,mul(A,H,fast))+finish(B,mul(B,H,fast))+(inc+K//2)//K
  keep=[i for i in frontier if min(nb[i])<j]
  choose=[0]+[3*frontier.index(i)+h for i in keep for h in (1,2,3)]
  W=P[choose]+T[choose]
  if min(nb[j])<j:
   W=np.concatenate((W,np.array([P[0]-T[0],X[0]+Y[0],X[0]-Y[0]])))
   keep.append(j)
  frontier=keep
  # Error radii in units of S^-1. Each transfer uses two terms.
  b=3*max(d,r)
  eh=ceil(alpha*(eh+3*m*err),Q**2)+b*K+3*m*b+ceil(d*K,2)
  err=ceil(alpha*err,Q**2)+b
 assert count==385 and W.shape==(1,1,1) and H.shape==(1,1)
 u=int(W[0,0,0]);h=K*int(H[0,0])
 assert u>err and h+eh<0
 lo=(h-eh)*10**6//(u-err)
 hi=ceil((h+eh)*10**6,u+err)
 print('D',D,'norm^2',u,'+/-',err,'numerator',h,'+/-',eh,'units 2^-37')
 print('energy interval (millionths)',lo,hi)
 return lo,hi
if __name__=='__main__':
 with np.load(Path(__file__).parent/'submission/mps.npz') as f:
  measure(f,'--split' in sys.argv)
