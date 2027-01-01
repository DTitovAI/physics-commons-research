import numpy as np
from scipy.special import jv,ive,jn_zeros
from scipy.optimize import brentq
def root(v):
 if v%1==0:return jn_zeros(int(v),1)[0]
 return brentq(lambda x:jv(v,x),jn_zeros(int(v),1)[0],jn_zeros(int(v)+1,1)[0])
def radial(n,T,r):
 v=n/2-1
 fun=lambda k:jv(v+1,k)*k*ive(v,(k*k+T)**.5)+jv(v,k)*(k*k+T)**.5*ive(v+1,(k*k+T)**.5)
 k=brentq(fun,root(v),root(v+1),xtol=1e-14)
 l=np.sqrt(k*k+T)
 WJ=jv(v+1,k*r)/jv(v+1,k)
 WI=ive(v+1,l*r)/ive(v+1,l)*np.exp(l*(r-1))
 u=k*r*jv(v+2,k*r)/jv(v+1,k*r)
 vI=l*r*ive(v+2,l*r)/ive(v+1,l*r)
 w=(u*WJ+vI*WI)/(WJ-WI)
 z=(l*l*u*WJ-k*k*vI*WI)/(l*l*WJ+k*k*WI)
 V=(l*l*WJ+k*k*WI)/(WJ-WI)
 q=(k*l/V)**2
 B=r*r*V/w
 d=T*r*r/w
 # analytic formula for a preferred over direct subtraction near boundary
 s=(jv(v,k*r)/jv(v+1,k)/k+ive(v,l*r)/ive(v+1,l)*np.exp(l*(r-1))/l)/(WJ-WI)
 a=s*r*V
 p=B-a;lam=B-d-a*q-2;D=z+w*lam
 f=a+1+w*p;e=a+1+w
 L=B-2
 g=w*(1+p/(a+w*p))**2-w-2
 dh=e*(w-z)+D+f
 t0=e*lam+(a-1)*D
 c0=L*f+(a-p)*D
 d0=(a*q+d)*f-(p-1)*z
 t=T/V
 R=q+t
 return locals()
def test(n,T,r,show=False):
 data=radial(n,T,r)
 w,z,a,q,p,B,d,lam,F,D,e,N,t,M,C0,D0,ex=[data[s] for s in 'w z a q p B d lam f D e L t dh c0 d0 g'.split()]
 u=w-z
 j=a/p
 eta=(1-2*j)/w
 extra=eta>N*q/n
 delta=np.maximum(eta,N*q/n)
 C=C0-delta*M
 Dq=D0-N*q/n*F+q*e/n*(lam+N*u/2)
 De=D0-eta*(F-e)+e/w*(1+j)*(j*(u+lam)-w)
 Drev=np.where(extra,De,Dq)
 Glog=(u+(a+1)*(1+lam))/e-(w*(1-j)+(w+j+j*j)*(u+lam))/((w+j)*(w+j+1))
 if show:
  print('n=2, T=1000, r=0.85. Scaled excess over old forward weight, new reverse increment, C, D:')
  print(*(format(arr[0],'.7g') for arr in (ex,delta,C,Drev)))
  assert ex[0]>0
 assert np.max(abs(z+a*q-n)) < 1.e-5
 for name,arr in [('p',p),('lambda',lam),('a decreasing',p-a*(1-z/w)),('2a-B0',a-p+d),
                  ('D0 difference',C0-D0),('C',C),('D',Drev),('y/H',N-ex),
                  ('g increasing on switched branch',np.where(ex>0,Glog,1))]:
  assert np.isfinite(arr).all() and arr.min()>0,(name,n,T,r[arr.argmin()],arr.min())
 assert np.all(delta>=ex-1e-8)
 return np.array([len(r),(ex>0).sum(),extra.sum()])

if __name__=='__main__':
 import scipy
 print('NumPy',np.__version__,'SciPy',scipy.__version__)
 test(2,1000,np.array([.85]),True)
 r=np.unique(np.r_[np.linspace(.01,.99,491),1-np.geomspace(.0001,.1,128)])
 total=np.zeros(3,dtype=int)
 for n in [2,3,4,5,6,7,8,9,12,16,24,32]:
  for T in [1.e-8,.001,1,10,25,50,100,200,500,1000,5000,1.e4,1.e5,1.e6]:
   total+=test(n,T,r)
 print('Grid points, forward switches active, reverse extra active:',*map(int,total))
 print('Floating-point diagnostics only. The proof uses analytic inequalities.')
