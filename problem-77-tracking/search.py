"""Candidate generator only. Run the integer certificate on any regenerated data."""
import sys
from pathlib import Path
import numpy as np, ctypes as ct
tau=2*np.pi
lib=ct.CDLL(str(Path(sys.argv[1]).resolve()))
lib.flow.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_double,ct.c_double]
lib.traceflow.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_double,ct.c_double]
def phi(x,t,diff=False,mx=.098):
    a=np.array(x,dtype='d',order='C',copy=True); assert a.shape==(3,)
    M=np.eye(3) if diff else None
    lib.flow(a.ctypes.data,M.ctypes.data if diff else None,t,mx)
    return (a,M) if diff else a
def trace(x,n,dt,mx=.15):
    a=np.array(x,dtype='d',order='C',copy=True); assert a.shape==(3,)
    Q=np.empty((n,3))
    lib.traceflow(a.ctypes.data,Q.ctypes.data,n,dt,mx)
    return np.vstack((x,Q))
def vel(x): return np.sin(x[[2,0,1]])+np.cos(x[[1,2,0]])
def unit(u): return u/np.linalg.norm(u)
def orth(v):
    a=unit(np.cross(np.eye(3)[np.argmin(abs(v))],v))
    return np.array([a,unit(np.cross(v,a))]).T
def project(x,D):
    f=vel(x);return np.eye(3)-np.outer(f,D)/(f@D)
def info(x,T):
    y,M=phi(x,T,True)
    W=orth(vel(x))
    B=W.T@M@W
    L,E=np.linalg.eig(B)
    E=W@E[:,np.argsort(-abs(L))]
    return np.rint((y-x)/tau).astype(int),L[np.argsort(-abs(L))],E
def fixedLine(a): return np.array((a,tau/4-a,tau/8))

def loop():
 a=1.73796256676042;T=15.82797345
 for k in range(4):
  x=fixedLine(a);y,M=phi(x,T,True)
  a1,t1=np.linalg.lstsq(np.array([(M-np.eye(3))@[1,-1,0],vel(y)]).T,y-x-tau,rcond=None)[0]
  a-=a1;T-=t1
 x=fixedLine(a);w,l,D=info(x,T)
 return x,T,l,D
x,T,l,D=loop()

def lines():
 for d in range(3):
  i,j,k=d,(d+1)%3,(d+2)%3
  for case in range(3):
   mat=np.zeros((2,3));mat[0,i]=1;mat[1,k]=1
   if case==0:
    mat[0,j]=1;v=[tau/4,tau/8];m=[tau,tau/2]
   elif case==1:
    mat[0,j]=-1;v=[-tau/4,3*tau/8];m=[tau,tau/2]
   else:
    mat[1]=0;mat[1,j]=1;v=[tau/4,0];m=[tau/2,tau/2]
   yield mat,np.array(v),np.array(m)
ls=list(lines())

def refine(row,steps,mu=1):
 d,t,_,i,target=row;A,v,M=ls[i];ksteps=0
 for it in range(steps+1):
  if it:d/=l[0];t+=T;target=target+tau*A@np.ones(3)
  for k in range(12):
   y,L=phi(x+d*D[:,0],t,True,mx=.065)
   resid=A@y-target
   if max(abs(resid))<3e-8:break
   dz,dt=np.linalg.solve(A@np.array([L@D[:,0],vel(y)]).T,resid)
   if abs(dz)>abs(d)*.3 or abs(dt)>.8:return
   d-=dz;t-=dt
  else:return
  u=project(y,vel(y))@L@D[:,0]
  w=unit(np.cross(*A));angle=abs(unit(u)@unit(np.cross(w,vel(y))))
  if mu:print(i,it,'%.10f %.4f %.3g %.4g %.2g'%(d,t,np.linalg.norm(u),2*angle*np.sqrt(max(0,1-angle**2)),max(abs(resid))))
 return [d,t,_,i,list(target)]

seeds=[[1.3789986311980563e-05, 55.62208569897871, 0.9655524654273799, 2, [26.703537555513243, 18.84955592153876]], [9.187458382512259e-06, 97.61600354318178, 0.7681564998169024, 5, [39.269908169872416, 25.132741228718345]]]
rows={j:refine(row,1) for j,row in enumerate(seeds,2)}

def arc(mode,dl=.38):
 if mode<0:
  g=np.eye(3);a=np.ones(3)*tau
  n=round(T/dl)
  t=T/n;P=trace(x,n,t,.05);P[-1]=x+a
 else:
  z,life,_,ii,targ=rows[mode]; A,_,_=ls[ii]
  n=int(round(life/dl));t=life/n
  B=np.eye(3)-2*A.T@A
  S=-np.eye(3)[[1,0,2]];g=B@S;a=B@np.full(3,tau/4)+2*A.T@targ
  P=trace(x+z*D[:,0],n,t,.05);P[0]=x
  err=np.linalg.norm(A@P[-1]-targ)
  P[-1]+=A.T@(targ-A@P[-1])
  P=np.vstack([P,P[-2::-1]@B.T+2*A.T@targ])
  print('hit discrepancy',err,'shift',a/tau)
 U=[D[:,0]];V=[g@D[:,1]]
 C=[];M=[]
 for p,y in zip(P,P[1:]):
  v,m=phi(p,t,True);m=project(y,vel(y))@m
  u=m@U[-1];C.append(np.linalg.norm(u));U.append(unit(u));M.append(m)
 for j in range(len(P)-1,0,-1):
  p=P[j-1];m=phi(P[j],-t,True)[1]
  V.append(unit(project(p,vel(p))@m@V[-1]))
 V=V[::-1]
 U[-1]=np.sign(U[-1]@(g@D[:,0]))*g@D[:,0];V[0]=np.sign(V[0]@D[:,1])*D[:,1]
 return P,np.array(U),np.array(V),np.array(M),g,a,t
def sizes(C,b=35e-6,r=1.019,floor=2.5e-6,extra=.5):
 # r constant desired minimal expansion; match central exit even at offset start
 A=np.linalg.norm(C,axis=1)
 xlist=[b]
 for c in A[::-1]:xlist.append(max(floor,xlist[-1]*r/c))
 xlist=np.array(xlist[::-1]);xlist[0]=b
 return xlist

def make(name,b=44e-6,r=1.019,floor=2.5e-6,dl=.38):
 q=2**52
 def to_ticks(Y):return np.rint(Y*q/tau).astype('int64')
 data=[]
 for j in (-1,2,3):
  P,U,V,M,g,a,t=arc(j,dl)
  su=sizes((M@U[:-1,:,None])[:,:,0],b,r,floor);sv=su[::-1]
  # Source and target tangent signs are forced to match the base.
  U[0],V[0]=D.T;U[-1],V[-1]=(g@D).T
  frames=np.concatenate((to_ticks(P),to_ticks(U*su[:,None]),to_ticks(V*sv[:,None])),axis=1)
  if j==-1:base=frames[0].copy()
  frames[-1,:]=np.concatenate([g@p for p in base.reshape(3,3)]).astype('int64')
  frames[-1,:3]+=np.rint(4*a/tau).astype("int64")*(q//4)
  assert np.array_equal(frames[0],base)
  data.append([len(M),round(t*q)])
  data.extend(frames)
 with Path(name).open('x') as output:output.write(''.join(' '.join(str(z) for z in v)+'\n' for v in data))

make(sys.argv[2],3e-6,1+.042*.52,3.8e-7,.52)
