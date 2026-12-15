import numpy as np, ctypes as c, time, sys
from scipy.optimize import minimize
from scipy.spatial import ConvexHull
from pathlib import Path
home=Path(__file__).parent
(home/'scans').mkdir(exist_ok=True)
lib=c.CDLL(str(home/'field.dylib'))
lib.calc.restype=c.c_double
lib.calc.argtypes=[c.c_int,c.c_int,c.c_void_p,c.c_void_p]
def unit(x):return x/np.linalg.norm(x,axis=1)[:,None]
def get(x,m=None):
 x=np.ascontiguousarray(x,dtype=np.float64)
 m=m or len(x)
 g=np.empty((m,3))
 return lib.calc(len(x),m,x.ctypes.data,g.ctypes.data),g
def fg(v):
 x=unit(v.reshape(-1,3))
 E,g=get(x)
 g-=x*(g*x).sum(1)[:,None]
 g/=np.linalg.norm(v.reshape(-1,3),axis=1)[:,None]
 return E,g.ravel()
def opt(x,maxiter=1200):
 n=len(x)
 s=minimize(fg,x.ravel(),method='L-BFGS-B',jac=True,options={'gtol':1e-10,'ftol':1e-16,'maxcor':17,'maxiter':maxiter})
 return unit(s.x.reshape(n,3)),s.fun,s.nit
def spiral(n,k=0):
 i=np.arange(n)
 z=(2*i+1)/n-1
 r=np.sqrt(1-z*z)
 a=(np.sqrt(5)-1)*np.pi*i if k==0 else (3.809+k*0.019)*np.sqrt(n)*np.arcsin(z)/2
 return np.array([r*np.sin(a),r*np.cos(a),z]).T.copy()
def defects(x):
 z=np.bincount(ConvexHull(x).simplices.ravel())
 return list(np.bincount(z,minlength=9)[4:9])
def keep(x,key):
 n=len(x)
 E=get(x)[0]
 f=home/'scans'/('%s-%d.npy'%(key,n))
 if not f.is_file() or get(np.load(f))[0]>E:np.save(f,x)
if __name__=='__main__':
 for n in [532,743,752,812,912,972,1382,2000,2832,4352]:
  t=time.time()
  x,E,it=opt(spiral(n,1))
  print(n,round(E,9),it,defects(x),round(time.time()-t,3),flush=True)
  keep(x,'sp1')
