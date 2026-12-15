"""Diagnostic independent matrix implementation. No tolerances used by the proof."""
from functools import reduce
from step import *
import numpy as np
I=np.eye(2)
X=np.array([[0,1],[1,0]])
Z=np.diag([1,-1])
Y=1j*X@Z
def P(i):
 return reduce(np.kron,([I,X,Z,Y][((i>>j)&1)+2*((i>>(j+3))&1)] for j in (2,1,0)))
M=np.stack(list(map(P,range(64))))
def value(pair):return pair[0]+7**.5*pair[1]
def vec(u):return np.array(list(map(value,u)))
R=[np.tensordot(vec(u),M,axes=1)/8 for u in states]
for x in R:assert np.min(np.linalg.eigvalsh(x))>0
def paired(p,q):
 return bool(np.any(M[p]@M[q]!=M[q]@M[p]))
def dual(P,t):
 d=[]
 for i in range(3):
  for x in range(1,64):
   if i==0 and t and x==P[2]:continue
   if any(paired(x,y)!=((not t or i==2)and j==i)for j,y in enumerate(P)):continue
   if any(paired(x,y)!=(t and i==1 and j==0)for j,y in enumerate(d)):continue
   d.append(x);break
 assert len(d)==3
 return d
def compare(file):
 lines=iter(Path(file).read_text().splitlines())
 last=None;count=0;error=0
 for line in lines:
  n,m,t,a,b,c,d,e,f,s=map(int,line.split())
  ids=(n,m,t,a,b,c,d,e,f)
  if ids!=last:
   last=ids
   u=[a,b,c];v=[d,e,f]
   A=dual(u,t);B=dual(v,t)
   def kron(i,j):return np.kron(M[j],M[i])
   checks=[kron(i,j) for i,j in zip(u,v)]
   J=np.eye(64,dtype=complex)
   if t:axes=[kron(A[0],0),kron(0,B[0]),kron(A[2],B[2]),kron(A[1],0),kron(0,B[1]),kron(c,0)]
   else:axes=[kron(i,j)for i,j in zip(A,B)]+[kron(i,0)for i in u]
   def obs(k):
    L=J
    for j in range(3):
     if k>>j&1:L=L@axes[j]
     if k>>(j+3)&1:L=L@axes[j+3]
     if k>>j&k>>(j+3)&1:L=L*1j
    return L
   O=np.stack(list(map(obs,range(64)))).reshape(64,-1)
   rho=np.kron(R[m],R[n])
  h=J
  for j,U in enumerate(checks):h=h@(J+(-1)**(s>>j&1)*U)
  assert np.array_equal(h@h,8*h) and np.trace(h)==64
  sigma=h@rho@h/8
  calc=O @ sigma.T.reshape(-1)
  row=list(map(int,next(lines).split()))
  assert len(row)==128
  goal=vec(zip(row[::2],row[1::2]))
  assert goal[0]>0
  err=np.max(abs(calc-goal))/goal[0]
  assert err<2.e-11
  error=max(error,err);count+=1
 print(file,count,'branches, worst discrepancy relative to denominator',format(error,'.3g'))
 return count
if __name__=='__main__':
 assert compare('samples.txt')==336
 compare('pending.txt')

