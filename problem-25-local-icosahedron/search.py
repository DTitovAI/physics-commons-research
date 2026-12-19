"""Fresh search. No input coordinates."""
import numpy as np,itertools,sys
from scipy.optimize import brentq,minimize
from scipy.spatial import cKDTree
np.seterr(all='ignore')
def unit(x):
    return x/np.linalg.norm(x,axis=-1,keepdims=True)
def vertices():
    g=(1+np.sqrt(5.))/2
    return unit(np.array([np.roll([0,a,b*g],i) for i in range(3) for a,b in itertools.product((1,-1),repeat=2)]))
def flags():
    v=vertices()
    for a,b,c in itertools.permutations(v,3):
        if min(a@b,b@c,a@c)>.4 and np.cross(a,b)@c>0:
            yield unit(np.array([a,a+b,a+b+c]))
def orbit():
    T=np.array(list(flags()))
    W=np.linalg.inv(T[0])
    def seed(x):
        return W@np.array([x,((1+x)/2)**.5,((1+2*x)/3)**.5])
    c=brentq(lambda t:np.linalg.norm(seed(t))-1,.87,.93,xtol=1e-15)
    return np.vstack((vertices(),np.linalg.solve(T,np.tile(T[0]@seed(c),(len(T),1))[...,None])[...,0]))
def distances(x):
    i,j=np.triu_indices(len(x),1)
    return (x[i]*x[j]).sum(1),i,j
def rigidity(x,tol=1e-7):
    r,i,j=distances(x)
    a=r.max()-r<tol
    y,z=i[a],j[a]
    A=np.zeros((len(y),len(x),3))
    ind=np.arange(len(y))
    A[ind,y]=x[z]-r[a,None]*x[y]
    A[ind,z]=x[y]-r[a,None]*x[z]
    s=np.linalg.svd(A.reshape(len(y),-1),compute_uv=False)
    print(len(x),'cos',r.max(),'contacts',a.sum(),'degrees',np.unique(np.bincount(np.r_[y,z],minlength=len(x)),return_counts=True),
      'rank',sum(s>1e-7),'wanted',2*len(x)-3,'edge singular',s[2*len(x)-4:2*len(x)-1],flush=True)
def fit(x,ladder=(50,200,700,3000,2.e4,1.e5,1.e6,1.e7,1.e9,1.e11)):
    n=len(x)
    def fun(y):
        p=y.reshape(n,3)
        a=np.linalg.norm(p,axis=1)
        u=p/a[:,None]
        D=u@u.T
        np.fill_diagonal(D,-3)
        best=D.max()
        W=np.exp((D-best)*beta)
        total=W.sum()
        G=(2/total)*(W@u)
        G=(G-(G*u).sum(1)[:,None]*u)/a[:,None]
        return best+np.log(total/2)/beta,G.ravel()
    for beta in ladder:
        res=minimize(fun,x.ravel(),jac=True,method='L-BFGS-B',
           options={'maxiter':350,'gtol':1e-12,'ftol':2e-15,'maxcor':19})
        x=unit(res.x.reshape(n,3))
    return x
def fibonacci(n):
    a=(np.arange(n)+.5)/n
    t=2*np.pi*n*a*((np.sqrt(5)-1)/2)
    z=1-2*a
    r=np.sqrt(1-z*z)
    return np.c_[r*np.cos(t),r*np.sin(t),z]
def main(n,k,out):
    rng=np.random.default_rng(2519+n)
    x=orbit() if n==72 else fibonacci(n)
    rigidity(x)
    best=1
    for idx in range(k):
        if idx<9:y=unit(x+[0,.001,.01,.02,.04,.07,.09,.13,.2][idx]*rng.standard_normal(x.shape))
        else:y=unit(rng.standard_normal(x.shape))
        z=fit(y)
        f=max(distances(z)[0])
        if f<best:
            best=f
            np.save(out,z)
            print(idx,end=' ')
            rigidity(z)
if __name__=='__main__':main(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
