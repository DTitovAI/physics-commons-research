"""Search script for angular support boxes. Verification is independent."""
import itertools as it,math
import numpy as np
from functools import lru_cache
import scipy.sparse as sp
from scipy.optimize import linprog
from cells import field
import time
from math import cos,sin,radians
target=.49
# Ordering and coordinates: pair = +/-sin(a) along x; common positive z.
# Third direction has nonnegative x,y and fourth nonpositive y, f+g<=pi.
# b,d are signed latitudes from yz plane; f,g longitudes from -z.
root=((54,79),(0,90),(0,90),(-90,90),(0,180))
@lru_cache(None)
def sc(h):return sin(radians(h)),cos(radians(h))
def endpoints(box):
 (a0,a1),(b0,b1),(f0,f1),(d0,d1),(g0,g1)=box
 pm=[[(s*sc(a)[0],0.,sc(a)[1]) for a in [a0,a1]] for s in [1,-1]]
 for lat,az,e in [(box[1],box[2],1),(box[3],box[4],-1)]:
  pm.append([(sc(b)[0],e*sc(b)[1]*sc(f)[0],-sc(b)[1]*sc(f)[1]) for b,f in it.product(lat,az)])
 return np.array(pm[0]+pm[1]+pm[2]+pm[3])
def sinrange(a,b):
 sa=sc(a)[0];sb=sc(b)[0];return min(sa,sb),1. if a<=90<=b else max(sa,sb)
def crange(a,b):
 ca=sc(a)[1];cb=sc(b)[1];return (-1. if a<=180<=b else min(ca,cb)),(1. if a<=0<=b else max(ca,cb))
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def mul(x,y):
 s=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]]
 return min(s),max(s)
def ab(x):return (0 if x[0]<=0<=x[1] else min(abs(x[0]),abs(x[1])),max(abs(x[0]),abs(x[1])))
def prune(box):
 a,b,f,d,g=box
 if f[0]>g[1] or f[0]+g[0]>180:return 1
 D=-sc(2*a[1])[1]+1e-10
 c=crange(*a);s=sinrange(*a);x=sinrange(*b);u=sinrange(*d);y=crange(*b);v=crange(*d)
 if (s[0]*x[0]+mul(mul(c,y),crange(*f))[0])>D:return 2
 if (s[0]*ab(u)[0]+mul(mul(c,v),crange(*g))[0])>D:return 3
 l=f[0]+g[0];h=min(f[1]+g[1],180.)
 if -mul(x,u)[1]-mul(mul(y,v),crange(l,h))[1]>D:return 4
 lhs=ab(add(mul(mul(x,v),sinrange(*g)),mul(mul(u,y),sinrange(*f))))[0]*c[0]
 if lhs>s[1]*v[1]*y[1]*sinrange(l,h)[1]+1e-10:return 5
 return 0
def cut(box,i):
 a,b=box[i];mid=(a+b)/2
 return [box[:i]+(r,)+box[i+1:] for r in [(a,mid),(mid,b)]]
def widths(box):
 a,b,c,d,e=box
 return np.array([a[1]-a[0],b[1]-b[0],(c[1]-c[0])*crange(*b)[1],d[1]-d[0],(e[1]-e[0])*crange(*d)[1]])
def mass(G,n):
 M=G@field(n);return M[:,0],M[:,1:4],M[:,4:]
ix=np.array([0,0,1,1,2,2,2,2,3,3,3,3])
@lru_cache(None)
def fixed(n,k):
 F=field(n);N=len(F);weights=F[:,0];X=F[:,1:4]/weights[:,None];Q=F[:,4:]/weights[:,None]
 U=sp.kron(sp.csr_matrix(np.ones((1,k))),sp.eye(N))
 eq=sp.kron(sp.eye(k-1,k),sp.csr_matrix(Q.T))
 A=sp.vstack([U,eq],format='csc')
 return N,weights,X,A,np.r_[weights,np.zeros((k-1)*5)]
def lp(n,box,k=4,r=.49007,extra=True):
 # A nonnegative partition with exactly vanishing quadrupoles.
 points=endpoints(box)
 N,p,X,A,b=fixed(n,k)
 block=[]
 for j in range(k):
  t=r-points[ix==j]@X.T
  # Conditional y moment directed into the correct semiplane.
  if j>1 and extra:t=np.vstack([t,(2*j-5)*X[:,1]+1e-5])
  block.append(sp.csr_matrix(t))
 L=sp.block_diag(block,format='csc')
 score=np.concatenate([t.mean(0).A1 for t in block])
 res=linprog(score,A_ub=L,b_ub=np.zeros(L.shape[0]),A_eq=A,b_eq=b,bounds=(0.,None),method='highs-ds',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9,'presolve':False})
 if not res.success:return None
 G=res.x.reshape(k,-1)/p
 G=np.vstack([G,np.zeros((4-k,N))])
 t,mom,Q=mass(G,n)
 active=t>1e-8
 if np.min((mom[ix]*points).sum(1)-t[ix]*target)<-1e-8:return None
 if mom[2,1]<-1e-9 or mom[3,1]>1e-9:return None
 return G
