import numpy as np,sys,time
from scipy.linalg import eigh_tridiagonal,svd
from pathlib import Path
pauli=np.array([[[1.,0],[0,-1]],[[0.,1],[1,0]],[[0.,1],[-1,0]]])
def graph(L,mode):
 order=[(x,y if not x%2 else L-1-y) for x in range(L) for y in range(L)]
 if mode==1:order=sorted(order,key=lambda p:(p[0]-p[1],(-1)**(p[0]-p[1])*p[0]))
 if mode==2:order=sorted(order,key=lambda p:(p[0]//2,p[1]*(-1)**(p[0]//2),p[0]))
 index={p:i for i,p in enumerate(order)}
 nb=[[] for _ in order]
 for i,(x,y) in enumerate(order):
  for a,b in ((1,0),(0,1),(1,1)):
   j=index.get((x+a,y+b))
   if j is not None:nb[i].append(j);nb[j].append(i)
 return order,nb
def empty():return np.zeros((1,1)),{}
def plus(env,j,inc):
 H,edge=env
 h=np.kron(H,np.eye(2))
 for i in nb[j]:
  if i in edge:
   for z,f,P in zip(edge[i],[1,1,-1],pauli):h+=f*np.kron(z,P)
 new={i:np.kron(v,np.eye(2)) for i,v in edge.items() if any((r-j)*inc>0 for r in nb[i])}
 if any((r-j)*inc>0 for r in nb[j]):new[j]=np.kron(np.eye(len(H)),pauli)
 return h,new
def compress(env,A):
 H,edge=env
 return A.T@(H@A),{i:A.T@(v@A) for i,v in edge.items()}
def operation(L,R):
 h,A=L;g,B=R
 u=[];v=[]
 for i,b in A.items():
  bs=sum(B[j] for j in nb[i] if j in B)
  if isinstance(bs,int):continue
  u.extend(b);v.extend(bs)
 U=np.array(u);V=np.array(v)
 if not len(U):return lambda x:h@x+x@g
 a=len(h);b=len(g)
 W=U.transpose(1,0,2).reshape(a,-1).copy()
 def act(x):
  return h@x+x@g+W@(x@V).reshape(-1,b)
 return act
def lanczos(x,f,k):
 shape=x.shape
 x=x/np.linalg.norm(x)
 V=np.zeros((k,x.size))
 prev=0
 aa=[];bb=[]
 for i in range(k):
  V[i]=x.ravel()
  v=f(x)
  alpha=(x.ravel()@v.ravel())
  aa.append(alpha)
  v-=alpha*x
  if i:v-=bb[-1]*prev
  beta=np.linalg.norm(v)
  if beta<1e-10 or i==k-1:break
  prev=x;x=v/beta;bb.append(beta)
 if len(aa)==1:return x,aa[0]
 w,Q=eigh_tridiagonal(aa,bb)
 return (Q[:,0]@V[:len(aa)]).reshape(shape),w[0]
def generate(L,mode,schedule,seed=12):
 global nb
 rng=np.random.default_rng(seed)
 order,nb=graph(L,mode);N=L**2
 # Initial 120 degree coherent state plus a weak random perturbation
 A=[]
 for x,y in order:
  a=(x+y)*np.pi/3+.06*rng.normal()
  A.append(np.array([np.cos(a),np.sin(a)]).reshape(1,2,1))
 left=[None]*(N+1);right=left.copy();left[0]=empty();right[N]=empty()
 for j in range(N-1,-1,-1):right[j]=compress(plus(right[j+1],j,-1),A[j].transpose(2,1,0).reshape(-1,1))
 t=time.time()
 for D,steps in schedule:
  for inc in (1,-1):
   for i in (range(N-1) if inc==1 else range(N-2,-1,-1)):
    EL=plus(left[i],i,1);ER=plus(right[i+2],i+1,-1)
    l,r=len(EL[0]),len(ER[0])
    x=A[i].reshape(l,-1)@A[i+1].reshape(-1,r)
    x=x.reshape(l,2,-1).transpose(0,2,1).reshape(l,r)
    y,e=lanczos(x,operation(EL,ER),steps)
    U,s,W=svd(y,full_matrices=False,check_finite=False)
    c=min(D,len(s))
    U=U[:,:c].copy();s=s[:c]/np.linalg.norm(s[:c]);V=W[:c].T.copy()
    if inc==1:left[i+1]=compress(EL,U);V*=s
    else:right[i+1]=compress(ER,V);U*=s
    A[i]=U.reshape(-1,2,c)
    A[i+1]=V.reshape(-1,2,c).transpose(2,1,0)
   print(D,inc,steps,e,round(time.time()-t,2),flush=True)
  if L==12:
   name=f'scratch/deep{mode}-{D}.npz'
   np.savez(name,order=np.array([L*x+y for x,y in order]),**{f'A{i}':v for i,v in enumerate(A)})
 return e
if __name__=='__main__':
 mode=int(sys.argv[1])
 generate(12,mode,[(4,18),(8,12),(12,10),(16,9),(24,8),(32,8),(40,8),(48,7),(56,7),(64,7),(64,7),(80,7),(96,7),(112,7),(128,7),(128,7),(128,7)])
