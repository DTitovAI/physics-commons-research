import numpy as np,sys,time
from scipy.optimize import linprog
from numpy.polynomial.legendre import legvander
n=972
def solve(count,scale,d):
 # parameter by chord length r with breakpoints near contact
 h=np.linspace(.09,scale,count+1)
 h=np.r_[0,h,2.]
 w=np.round(h*1e6).astype(np.int64)
 h=w/1.e6
 x=1-.5*h*h
 a=2/(h[1:]+h[:-1])
 P=legvander(x,d+1).T
 p=(P[:-2]-P[2:])/(2*np.arange(1,d+1)+1)[:,None]
 M=np.diff(p)/(-np.diff(x))
 M=np.vstack((np.ones_like(a),M))
 L=np.arange(1,145)
 t=time.time()
 for it in range(25):
  r=linprog(a,A_ub=-M[L],b_ub=np.ones(len(L))*(1-1e-7),A_eq=M[:1],b_eq=[n-1],method='highs-ipm',options={'primal_feasibility_tolerance':1.e-9,'dual_feasibility_tolerance':1.e-9,'ipm_optimality_tolerance':1e-9})
  if not r.success:print(r.message);break
  b=r.x
  v=1+M@b
  print(count,scale,it,len(L),sum(b>1.e-8),r.fun*n/2,round(v.min(),8),v.argmin(),sum(v<0),round(time.time()-t,3),flush=True)
  z=np.where(v<2.e-8)[0]
  if not len(z):
   np.savez('smooth%d.npz'%count,w=w,b=b)
   break
  L=np.union1d(L,np.union1d(z[:45],z[np.argsort(v[z])[:35]]))
if __name__=='__main__':solve(int(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]))
