"""Internal search for a mixed-setting sanity check. No answer files are inputs."""
import numpy as np
from scipy.optimize import linprog
from scipy import sparse
import os,json
rng=np.random.default_rng(82914)
n=8
v=np.array([[0,0,5],[5,0,0],[0,5,0],[3,0,4],[0,3,4],[-3,0,4],[0,-3,4],[4,0,3]],dtype=int)
def targets():
 g=[]; N=1125 # eta=2/3, all entries in units 1/1125
 for a in v:
  for i in (1,-1): g.append((25+3*i*a[2])*15)
 for a in v:
  for i in (1,-1):
   for b in v:
    for j in (1,-1):
     g.append(125+15*(i*a[2]+j*b[2])+i*j*((a*[4,4,5])@b))
 return N,np.array(g,int)
def reps(strats):
 U=(strats[:,:,None]==[1,-1]).astype(np.int32)
 a,b=U[:,:8].reshape(-1,16),U[:,8:].reshape(-1,16)
 pair=a[:,:,None]*b[:,None,:]
 pi,pj=np.triu_indices(16)
 return np.column_stack((np.full(len(a),2,dtype=int),a+b,(pair+pair.transpose(0,2,1))[:,pi,pj])).astype(float)
N,g=targets()
i,j=np.triu_indices(16)
rhs=np.r_[N,g[:16],g[16:].reshape(16,16)[i,j]]*2
rho=5000
# reserve 1/rho per nonvanishing pair, 13/rho per one-sign marginal, 200/rho silence
M0=(g[16:].reshape(16,16)>0).astype(int)
saved=np.r_[M0.sum()+4*13+200,M0.sum(1)+13,M0[i,j]]
rhs=rho*rhs-2*N*saved
N*=rho
assert min(rhs)==0
def run():
 ncol=8000
 tab=rhs[17:]
 S=rng.choice(np.array([-1,0,1],dtype=np.int8),size=(ncol,16),p=[.22,.33,.45])
 for it in range(18):
  M=reps(S)
  S=S[(M[:,rhs==0]==0).all(1)]
  M=reps(S); active=rhs>0
  # RMP with artificials, positive costs only for errors
  A=np.column_stack((M[:,active].T,np.eye(active.sum())))
  cost=np.r_[np.zeros(len(S)),np.ones(active.sum())]
  sol=linprog(cost,A_eq=sparse.csc_matrix(A),b_eq=rhs[active]/N,method='highs-ds')
  assert sol.success
  print('round',it,'residual',sol.fun,'rows',active.sum(),'columns',len(S),'support',(sol.x[:len(S)]>1e-8).sum(),flush=True)
  if sol.fun<1e-9:
   z=sol.x[:len(S)]>1e-8
   return M[z,:].astype(int).T,S[z]
  w=np.full(len(rhs),-1000.)
  w[active]=sol.eqlin.marginals
  Q=np.zeros((16,16))
  Q[i,j]=w[17:]
  Q=Q+Q.T
  from itertools import product
  allrows=np.array(list(product([1,0,-1],repeat=n)),np.int8)
  indicators=(allrows[:,:,None]==[1,-1]).reshape(-1,16)
  pay=(indicators@Q+w[1:17]).reshape(-1,8,2)
  val=2*w[0]+indicators@w[1:17]+np.maximum(0,pay.max(2)).sum(1)
  order=np.argsort(-val)[:180]
  assert val[order[0]]>1e-8
  replies=np.where(pay[order].max(2)>0,1-2*pay[order].argmax(2),0)
  S=np.vstack([S,np.column_stack((allrows[order],replies)).astype(np.int8)])
 raise ValueError('no solution in test')
def exact(M,rhs):
 # Fraction-free elimination on independent rows, with consistency checked later
 from fractions import Fraction as F
 import scipy.linalg
 ix=scipy.linalg.qr(M.T,pivoting=True)[2][:M.shape[1]]
 A=[list(map(int,M[j]))+[int(rhs[j])] for j in ix]
 n=len(A)
 old=1
 for h in range(n):
  if not A[h][h]:
   k=next(k for k in range(h+1,n) if A[k][h])
   A[h],A[k]=A[k],A[h]
  row=A[h]
  for k in range(h+1,n):
   x=A[k][h]
   for l in range(h+1,n+1):
    A[k][l]=(A[k][l]*row[h]-row[l]*x)//old
  old=row[h]
 vals=[F(0) for _ in range(n)]
 for h in reversed(range(n)):
  vals[h]=(A[h][-1]-sum(A[h][j]*vals[j] for j in range(h+1,n)))/F(A[h][h])
 assert min(vals)>0 and 2*sum(vals)==rhs[0] and list(M.astype(object)@vals)==list(rhs)
 return vals
if __name__=='__main__':
 B,T=run()
 x=exact(B,rhs)
 from math import lcm
 den=lcm(*(w.denominator for w in x))
 print('denominator',den*2*N)
 with open('reserve'+str(rho)+'.json','x') as out:
  json.dump(dict(denominator=den*2*N,entries=[[int(w*den),list(map(int,s[:8])),list(map(int,s[8:]))] for w,s in zip(x,T)]),out)
