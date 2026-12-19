"""Exploratory real compressed-network search. Outputs do not certify gates."""
import numpy as np
from scipy.optimize import minimize
from itertools import permutations,combinations_with_replacement
import sys
def setup(n,defect):
    rows=[];terms=[];k=n+defect
    for j in range(8):
        src=[(),(0,),(0,),(1,),(1,),(0,1),(0,1),(0,1)][j]
        out=[(),(0,),(1,),(0,),(1,),(0,0),(0,1),(1,1)][j]
        q=tuple(range(2,n))
        for perm in permutations(out+q):
            rows.append(j)
            terms.append([a*n+b for a,b in zip(perm,src+q)]+[k*n+2]*(2-len(src)))
    terms=np.array(terms)
    ids=np.array(rows)
    coeff=np.eye(8)[ids].T
    i,j=np.triu_indices(n)
    ids2=(ids[:,None]* (k*n+3)+terms).ravel()
    def everything(x):
        v=np.append(x,1.)[terms]
        u=coeff@v.prod(axis=1)
        p,c,h,g,d,e,f,r=u
        s,t=x[-2:]
        B=x[:-2].reshape(k,n)
        G=B.T@B-np.eye(n)
        fun=-s*t*p
        val=np.r_[c-s*p,h,g,d-t*p,e,f+s*t*p,r,G[i,j]]
        w=np.ones_like(v)
        w[:,1:]=np.cumprod(v[:,:-1],axis=1)
        w[:,:-1]*=np.cumprod(v[:,1:][:,::-1],axis=1)[:,::-1]
        jac=np.bincount(ids2,weights=w.ravel(),minlength=8*(k*n+3)).reshape(8,-1)[:,:-1]
        grad=jac[0]*(-s*t)
        grad[-2:]=[-t*p,-s*p]
        cons=jac[1:].copy()
        cons[0]-=s*jac[0];cons[3]-=t*jac[0];cons[5]-=grad
        cons[0,-2]-=p;cons[3,-1]-=p
        dG=np.zeros((len(i),k,n))
        dG[np.arange(len(i)),:,i]+=B[:,j].T
        dG[np.arange(len(i)),:,j]+=B[:,i].T
        return fun,grad,val,np.vstack([cons,np.pad(dG.reshape(len(i),k*n),((0,0),(0,2)))])
    y=None
    def get(x):
        nonlocal y
        if y is None or not np.array_equal(x,y[0]):
            y=(x.copy(),everything(x))
        return y[1]
    return get
def run(n,loss,reps,seed):
    rng=np.random.default_rng(seed)
    k=n+loss
    get=setup(n,loss)
    best=0
    ok=0
    for it in range(reps):
        a=rng.normal(size=(k,n))
        a[n:]*=0.4
        B=np.linalg.qr(a)[0]
        x=np.r_[B.ravel(),1.,1.]
        if get(x)[0]>0: x[2::n][:k]*=-1
        opt=minimize(lambda x:get(x)[:2],x,method='SLSQP',jac=True,
                     bounds=[(None,None)]*(n*k)+[(0.55,1.)]*2,
                     constraints={'type':'eq','fun':lambda x:get(x)[2],'jac':lambda x:get(x)[3]},
                     options={'ftol':1.e-12,'maxiter':180})
        x=opt.x
        res=max(abs(get(x)[2]))
        if res<1.e-8 and opt.fun<-1.e-4:
            ok+=1
            if -opt.fun>best+1.e-9:
                best=-opt.fun
                print('best',it,best,best**2,'residual',res,x[-2:],flush=True)
                print(x[:-2].reshape(k,n),flush=True)
    print('search completed',n,loss,reps,seed,'converged nontrivial',ok, 'best squared',best**2,flush=True)
if __name__=='__main__':
    np.set_printoptions(precision=12,linewidth=150,suppress=True)
    run(*map(int,sys.argv[1:]))
