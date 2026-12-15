from shells import *
from scipy.spatial import cKDTree
from scipy.linalg import eigvalsh
import itertools,json
def tangent(x):
 b=unit(np.cross(x,np.eye(3)[np.argmin(abs(x),axis=1)]))
 return np.stack((b,np.cross(x,b)),axis=1)
def step(x):
 n=len(x)
 B=tangent(x)
 R=np.cross(x[:,None,:],B).reshape(-1,3)
 H=np.empty((n,2,n,2))
 g=np.empty((n,2))
 mx=0
 smallest=5
 for i,u in enumerate(x):
  d=u-x
  s=(d*d).sum(1);s[i]=np.inf
  p=s**(-.5);q=s**(-1.5)
  a=d@B[i].T
  b=(d[:,None,:]*B).sum(2)
  H[i]=q[None,:,None]*(np.einsum('ja,nka->jnk',B[i],B)-3*a.T[:,:,None]*b[None,:,:]/s[None,:,None])
  H[i,:,i,:]=3*(a.T*(q/s))@a+(p.sum()/2-q.sum())*np.eye(2)
  g[i]=-q@a
  mx=max(mx,np.sum(p**4))
  smallest=min(smallest,np.min(s)**.5)
 H=H.reshape(2*n,2*n)+R@R.T
 nu=np.linalg.norm(g)
 print(n,'res',nu,'rowsum',mx,'dist',smallest,'e',get(x)[0],flush=True)
 if nu<3.e-10:
  print('smallest',eigvalsh(H,subset_by_index=[0,3]),np.diag(H).max(),flush=True)
  return x,True
 v=np.linalg.solve(H,-g.ravel()).reshape(-1,2)
 return unit(x+np.einsum('ni,nij->nj',v,B)),False
def sym(x):
 G=np.array([np.diag(row)@np.roll(np.eye(3),k,axis=1) for k in range(3) for row in itertools.product([1,-1],repeat=3)])
 t=cKDTree(x)
 seen=set()
 out=[]
 for i in range(len(x)):
  if i in seen:continue
  dist,ids=t.query(x[i]@G)
  assert max(dist)<1.e-4
  m=np.mean((G@x[ids,:,None])[:,:,0],axis=0)
  a=m@G
  for j,v in zip(ids,a):
   if j not in seen:out.append(v)
   seen.add(j)
 print('orbits',len(seen),flush=True)
 return np.array(out)
if __name__=='__main__':
 x=sym(np.load(home/'scans/t0-47-972.npy'))
 for j in range(5):
  x,done=step(x)
  if done:break
  x=sym(x)
 np.save(home/'scans/nt-972.npy',x)
