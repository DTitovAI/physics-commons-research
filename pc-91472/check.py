"""Exact Bernstein proof of a uniform positive-root bound, Python >=3.10.
Run with assertions enabled. Floating-point eigenvalues only suggest disks.
Run with --save to save witnesses and --replay to use only integer/rational arithmetic.
"""
import sys
import json
from pathlib import Path
from math import comb, isqrt, lcm, floor, log2
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
import numpy as np
from charts import cell, controls, transform

CHARTS='0 10 11 8 4 5 60 61 62 70 71 31 32 t0 t1 high mid'.split()
weights=np.array([60//comb(6,i) for i in range(7)],dtype=object)

def bbox(X):
 return list(zip(X.min(axis=0),X.max(axis=0)))

def variations(ranges):
 # May skip any coefficient.  n,p are the two last-sign states.
 n=p=-10
 for lo,hi in ranges:
  n,p=(max(n,p+1,0) if lo<0 else n),(max(p,n+1,0) if hi>0 else p)
 return max(n,p,0)

def newton(B):
 for i in range(1,6):
  if max(x*x for x in B[i])<min(x*y for x in B[i-1] for y in B[i+1]):
   return True
 return False

@lru_cache(None)
def half(d):
 L=np.array([[comb(i,j)<<(d-i) for j in range(d+1)] for i in range(d+1)],dtype=object)
 return L,L[::-1,::-1]

def cut(L,R):
 # half split at t=1 on the compactified half-line. Include the junction.
 for k in range(7):
  if k+variations(L[:7-k])+variations(R[k:])>4:return False
  if not (L[6-k][0]<=0<=L[6-k][1] and R[k][0]<=0<=R[k][1]):break
 return True

@lru_cache(None)
def shift(k):
 # multiply by 2^6 to shift by k/2
 return np.array([[comb(6-i,j-i)*k**(j-i)*2**(6-j+i) if j>=i else 0 for i in range(7)] for j in range(7)],dtype=object)

def disk(X,a,b,r,d):
 # R((a+ib+rT)/d) scaled by 60 d^6
 if not (all(type(x) is int for x in (a,b,r,d)) and b>r>0 and d>0):return False
 P=[(1,0)]
 for _ in range(6):
  u,v=P[-1];P.append((a*u-b*v,b*u+a*v))
 def mat(k):
  return np.array([[comb(6,j)*comb(j,i)*P[j-i][k]*r**i*d**(6-j) if j>=i else 0 for i in range(7)] for j in range(7)],dtype=object)
 Y,Z=X@mat(0),X@mat(1)
 bottom=max(Y[:,1].min(),-Y[:,1].max(),Z[:,1].min(),-Z[:,1].max())
 if bottom<=0:return False
 squares=(Y*Y+Z*Z).max(axis=0)
 return bottom>sum(isqrt(x-1)+1 for i,x in enumerate(squares) if i!=1 and x)

def suggestions(X):
 # No floating-point comparison is used to accept a box.
 y=X.astype(float).mean(axis=0)/weights.astype(float)
 for z in sorted(np.roots(y[::-1]),key=lambda z:-z.imag):
  if z.imag<1e-9:break
  t=2.**(floor(log2(z.imag))-6)
  u=Q(t); yield (round(z.real/t)*u.numerator,round(z.imag/t)*u.numerator,16*u.numerator,u.denominator)

def accept(X,name,given):
 B=bbox(X)
 top=name.startswith('t')
 if not top and variations(B[:7])<=4:return ['v']
 if name=='0':
  if B[5][1]<=0 and B[7][0]>=0 and B[8][1]<=0:return ['j']
  return None
 if newton(B):return ['n']
 L,R=(bbox(X@W.T) for W in half(6))
 if not top and cut(L,R):return ['v2']
 if newton(L) or newton(R):return ['n2']
 if given is None or given[0]=='d':
  for data in (suggestions(X) if given is None else [given[1:]]):
   if disk(X,*data):return ['d',*data]
 if given is not None and given[0]=='s':
  _,k,index=given
  assert index in (0,1) and type(k) is int
  return given if newton(bbox((X[:,::-1] if index else X)@shift(k))) else None
 if given is None:
  for k in (2,-2,4,-4,8,-8,1,-1,6,-6):
   for index,A in enumerate((X,X[:,::-1])):
    if newton(bbox(A@shift(k))):return ['s',k,index]
 return None

def run(name):
 A=controls(cell(name))
 if name!='0':A*=weights
 assert all(type(x) is int for x in A.flat)
 path=Path(__file__).with_name('trees')/(name+'.json')
 data=iter(json.loads(path.read_text())) if '--replay' in sys.argv else None
 out=[]
 def step(V,depth):
  if depth>42:raise ArithmeticError('unresolved box')
  given=next(data) if data is not None else None
  ans=['+'] if given==['+'] else (accept(V.reshape(-1,V.shape[-1]),name,given) or ['+'])
  assert given is None or ans==given
  out.append(ans)
  if ans==['+']:
   i=depth%3
   for H in half(V.shape[i]-1):step(transform(V,H,i),depth+1)
 step(A,0)
 if data is not None:assert next(data,None) is None
 if '--save' in sys.argv:
  path.parent.mkdir(exist_ok=True)
  path.write_text(json.dumps(out,separators=(',',':'))+'\n')
 print(name,len(out),Counter(row[0] for row in out),flush=True)

if __name__=='__main__':
 if not __debug__:raise RuntimeError('Assertions must be enabled')
 for name in [s for s in sys.argv[1:] if not s.startswith('--')] or CHARTS:
  assert name in CHARTS
  run(name)
