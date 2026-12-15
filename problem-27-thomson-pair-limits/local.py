"""Stationarity, coercivity and energy certificate for N=972.
Requires NumPy and python-flint. Never run with assertions disabled.
"""
from pathlib import Path
from flint import arb,ctx
import numpy as np
import json,itertools
from fractions import Fraction
def dot(u,v):
 return u[0]*v[0]+u[1]*v[1]+u[2]*v[2]
def cross(u,v):
 return [u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]]
def unit(u):
 r=dot(u,u).sqrt()
 return [a/r for a in u]
def symmetry(data):
 T=set(tuple(map(Fraction,u)) for u in data)
 assert len(T)==972
 for a,b,c in T:
  assert (-a,b,c) in T and (b,c,a) in T
def axes(x):
 z=min(range(3),key=lambda k:float(abs(x[k])))
 b=unit(cross(x,[int(i==z) for i in range(3)]))
 return b,cross(x,b)
D=10**8
def mid(x):
 t=round(float(x)*D)
 assert abs(t)<10**12 and abs(x*D-t)<1
 return t
def gram(H):
 # H / D approx Hessian + RR^t with entry error < 1/D
 n=len(H)
 assert n==1944 and np.array_equal(H,H.T)
 L=np.linalg.cholesky(H/D-5.02*np.eye(n))
 assert np.all(np.isfinite(L)) and abs(L).max()<75
 Z=np.rint(10**7*L).astype(np.int64)
 # Diagonal of ZZ^t in Python integers before using signed 64-bit products
 assert all(sum(int(x)**2 for x in row)<10**18 for row in Z)
 # |entry| of each partial dot product <= 10^18 by Cauchy-Schwarz.
 V=H*10**6-Z@Z.T
 V[np.diag_indices(n)]-=502*10**12
 assert np.max(np.abs(V))<10**14
 bound=int(np.max(np.sum(np.abs(V),axis=1)))+n*10**6
 assert bound<2*10**12
 print('row residual incl. rounding < 0.02, coercivity > 5')
def run():
 assert __debug__
 ctx.prec=128
 pts=json.loads((Path(__file__).parent/'submission/thomson.json').read_text())['972']
 symmetry(pts)
 x=[unit([arb(a) for a in p]) for p in pts]
 n=len(x)
 B=[axes(p) for p in x]
 R=[cross(p,b) for p,t in zip(x,B) for b in t]
 H=np.zeros((2*n,2*n),dtype=np.int64)
 g=[arb(0) for _ in R]
 diag=[[arb(0),arb(0),arb(0)] for p in x]
 w=[arb(0) for p in x]
 phi=[arb(0) for p in x]
 E=arb(0)
 for i,p in enumerate(x):
  for j in range(i):
   y=x[j]
   d=[p[h]-y[h] for h in range(3)]
   s=dot(d,d)
   assert 100*s>1
   t=1/s.sqrt()
   q=t/s
   f=3*q/s
   E+=t
   phi[i]+=t
   phi[j]+=t
   u=1/(s*s)
   w[i]+=u
   w[j]+=u
   a,b=B[i];c,e=B[j]
   v,z=dot(d,a),dot(d,b)
   k,l=dot(d,c),dot(d,e)
   g[2*i]-=v*q
   g[2*i+1]-=z*q
   g[2*j]+=k*q
   g[2*j+1]+=l*q
   for ind,r,h in [(i,v,z),(j,k,l)]:
    A=diag[ind]
    A[0]+=f*r*r-q+t/2
    A[1]+=f*r*h
    A[2]+=f*h*h-q+t/2
   for ii,U,r in ((2*i,a,v),(2*i+1,b,z)):
    for jj,V,h in ((2*j,c,k),(2*j+1,e,l)):
     H[ii,jj]=H[jj,ii]=mid(q*dot(U,V)-f*r*h+dot(R[ii],R[jj]))
 for i,(a,b,c) in enumerate(diag):
  H[2*i,2*i]=mid(a+1)
  H[2*i,2*i+1]=H[2*i+1,2*i]=mid(b)
  H[2*i+1,2*i+1]=mid(c+1)
 # Pin down the *full* orthogonal symmetry group.
 assert sum(abs(y-phi[200])<arb('0.001') for y in phi)==12
 assert all(abs(y-phi[200])<arb('0.001') or abs(y-phi[200])>arb('0.03') for y in phi)
 for i in range(n):
  if i==200:continue
  d=[a-b for a,b in zip(x[i],x[200])]
  if i==876:assert dot(d,d).sqrt()<arb('0.1184')
  else:assert dot(d,d).sqrt()>arb('0.1198')
 print('orbit test: 12 possible images, unique nearest neighbour')
 assert all(y<40000 for y in w)
 assert sum(t*t for t in g)<arb('1e-20')
 print('gradient < 1e-10, R4 < 40000, distance > 0.1')
 print('center',E.str(25),flush=True)
 assert arb('455651.0809350883594519')<E<arb('455651.0809350883594520')
 gram(H)
if __name__=='__main__':run()
