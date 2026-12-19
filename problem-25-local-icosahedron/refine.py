"""Successive tangent linear programs with a trust region."""
from search import *
from scipy.optimize import linprog
def frame(x):
    a=np.eye(3)[np.argmin(abs(x),axis=1)]
    f=unit(np.cross(x,a))
    return np.stack((f,np.cross(x,f)),axis=1)
def slopes(x,w,i,j):
    A=np.zeros((len(i),len(x),2))
    rows=np.arange(len(i))
    A[rows,i]=np.einsum('nd,nkd->nk',x[j],w[i])
    A[rows,j]=np.einsum('nd,nkd->nk',x[i],w[j])
    return A.reshape(len(i),-1)
def optimize(x,steps=80,h=.001,verbose=False):
    n=len(x)
    i0,j0=np.triu_indices(n,1)
    def pairs(x):return np.einsum('ij,ij->i',x[i0],x[j0])
    for it in range(steps):
        r=pairs(x)
        best=r.max()
        w=frame(x)
        a=r>best-6*h-.0001
        A=slopes(x,w,i0[a],j0[a])
        v=linprog(np.r_[np.zeros(n*2),1.],np.c_[A,-np.ones(len(A))],(best-r[a])/h,
                  bounds=[(-1.,1.)]*(n*2)+[(None,None)],method='highs',
                  options={'primal_feasibility_tolerance':1.e-9,'dual_feasibility_tolerance':1.e-9})
        if not v.success:break
        step=h*np.einsum('ij,ijk->ik',v.x[:-1].reshape(n,2),w)
        y=unit(x+step)
        f=max(pairs(y))
        if verbose:print(it,best,h,h*v.fun,'new',f,'support',sum(v.ineqlin.marginals<-1e-10))
        if f<best:
            x=y
            if f<best+h*v.fun*.8:h=min(.01,h*1.7)
        else:h*=.28
        if h<5e-12:break
    return x
if __name__=='__main__':
    n=int(sys.argv[1])
    x=np.load(sys.argv[2])
    y=optimize(x,100,verbose=True)
    np.save(sys.argv[3],y)
    rigidity(y,2e-9)
