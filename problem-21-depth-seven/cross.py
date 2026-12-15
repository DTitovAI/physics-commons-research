"""Small independent regression tests of signs and indexing. Diagnostic only."""
import numpy as np
from groups import System,shapes
from contract import measure
X=np.array([[0,1],[1,0]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1,-1])
rng=np.random.default_rng(121)
def test_pairs():
 for k,graphs in enumerate(shapes(4),1):
  s=System(k)
  d=1<<k
  for E in graphs:
   f=rng.normal(size=d)+1j*rng.normal(size=d)
   f=f/np.linalg.norm(f)
   a=np.kron(f,f)
   ts=lambda v,w:v.conj()@w
   U=np.array([[1]])
   ops=[]
   for i in range(k):
    U=np.kron(U,X)
    ops.append([np.kron(np.eye(1<<(k-1-i)),np.kron(T,np.eye(1<<i))) for T in (X,Y,Z)])
   p=np.array([[ts(f,T@f).real for T in t] for t in ops])
   e=sum(sum(ts(f,A@B@f).real for A,B in zip(ops[i],ops[j]))-p[i]@p[j] for i,j in E)
   e-=1.45*np.sum(p*p)
   Q=s.lin(E,0,29)/1e6
   assert abs(ts(a[s.X],a[s.Y]*Q)-e)<1e-11
   b=np.kron(f,np.conjugate(U.T@f))
   T=rng.normal(size=len(s.X))
   assert abs(ts(a[s.X],a[s.Y]*s.flip(T))-ts(b[s.X],b[s.Y]*T))<1e-11
   assert abs(ts(a[s.X],a[s.Y]*(s.swap(T)-T)))<1e-11
 print('direct complex product tests passed')
def test_bonds():
 def product(b):return np.array(b,float).reshape(1,2,1)
 f={'order':np.arange(144)}
 for i in range(144):f['A%d'%i]=product([1,0] if (i//12)%2 else [0,1])
 a,b=measure(f)
 assert a<=-121000000<=b
 # 72 disjoint nearest-neighbour singlets with common dyadic scale
 for i in range(0,144,2):
  f['A%d'%i]=(np.eye(2)*round(2**18/np.sqrt(2))/2**18).reshape(1,2,2)
  f['A%d'%(i+1)]=np.array([[0,1],[-1,0]],float).reshape(2,2,1)
 # right-isometric at the second site
 a,b=measure(f)
 assert a<=-216000000<=b
 print('stripe and singlet energies enclosed')
if __name__=='__main__':test_pairs();test_bonds()
