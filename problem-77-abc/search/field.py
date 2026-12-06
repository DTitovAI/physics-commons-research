from pathlib import Path
import numpy as np, ctypes as ct
from scipy.optimize import root
tau=2*np.pi
lib=ct.CDLL(str(Path(__file__).resolve().parent/'field.dylib'))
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
def screen():
    from scipy.spatial import cKDTree
    grid=1000; n=226;dt=.05
    Q=np.array([trace(fixedLine(a),n,dt) for a in np.arange(grid)*tau/grid])
    X=(Q[:,:,0]+Q[:,:,1]-tau/4)/tau;Z=(Q[:,:,2]-tau/8)*2/tau
    r=np.hypot(X-X.round(),(Z-Z.round())*.5)
    from scipy.ndimage import minimum_filter
    roots=[]
    for i,j in np.column_stack(np.where((r==minimum_filter(r,(5,5),mode='wrap'))&(r<.035))):
        if j<10:continue
        m,k=round(X[i,j]),round(Z[i,j])
        def f(z):
            a,t=z
            if not .1< t < 16:return np.ones(2)*100
            x,y,w=phi(fixedLine(a),t)
            return np.array([x+y-tau/4-m*tau,w-tau/8-k*tau/2])
        R=root(f,[i*tau/grid,j*dt],tol=1e-11)
        if np.linalg.norm(R.fun)>1e-9:continue
        a,t=R.x; a%=tau
        u=fixedLine(a)
        if min([np.linalg.norm([a-aa,t-tt]) for aa,tt in roots]+[100])<1e-6:continue
        roots.append((a,t))
        wind,L,E=info(u,2*t)
        if abs(L[0])>1.1:
            print("%.14f %.14f"%(a,2*t),wind,'stretch %.4g log/T %.4g speed %.4g sin %.3g'%(L[0],np.log(abs(L[0]))/(2*t),np.linalg.norm(vel(u)),np.linalg.norm(np.cross(E[:,0],E[:,1]))))
if __name__=='__main__':screen()
