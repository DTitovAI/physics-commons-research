"""Local analysis of the nine-axis seed. Quaternions are scalar first."""
import numpy as np
from scipy.spatial.transform import Rotation as R
from scipy.optimize import minimize
from scipy.linalg import null_space
from itertools import combinations
import sys
N=9
pairs=list(combinations(range(N),2))
a,b=np.array(pairs).T
def mul(l,r):
    s,t=l[...,:1],r[...,:1];x,y=l[...,1:],r[...,1:]
    return np.concatenate((s*t-(x*y).sum(axis=-1,keepdims=True),s*y+t*x+np.cross(x,y)),axis=-1)
def conj(q):return q*np.array([1,-1,-1,-1])
def chart(x,base):
    return mul(base,np.c_[np.ones(9),np.vstack((np.zeros((1,3)),x.reshape(8,3)))])
def d2(q):
    u=mul(conj(q[a]),q[b])
    w,x,y,z=u.T**2
    return 4*y*z/((x+y)*(w+z))
def J(fun,x):
    return np.stack([fun(x+1e-18j*v).imag*1.e18 for v in np.eye(len(x))],axis=1)
def check(q,tol=1e-6):
    q=q/np.linalg.norm(q,axis=1)[:,None]
    F=lambda x:d2(chart(x,q));x=np.zeros(24)
    d=np.sqrt(F(x))
    E=d<d.min()+tol
    print('r',min(d)/(2-min(d)),'k',sum(E),'edges',np.array(pairs)[E].tolist())
    A=J(F,x)[E]
    s=np.linalg.svd(A,compute_uv=False)
    v=np.linalg.lstsq(np.vstack((A.T,np.ones(sum(E)))),np.r_[np.zeros(24),1],rcond=1.e-13)[0]
    print('tail',s[-6:],'stress residual',max(abs(v@A)),v)
    if len(s)>1:
        B=np.linalg.svd(A)[-1][len(s)-1:].T
        h=1e-6
        H=np.array([v@(J(F,h*y)[E]-J(F,-h*y)[E])/(2*h) for y in B.T])@B
        print('null hess',np.linalg.eigvalsh(H))
    return E,v
if __name__=='__main__':check(np.loadtxt(sys.argv[1]))
