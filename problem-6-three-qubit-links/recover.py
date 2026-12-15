"""Optional cross-platform search for an additional certificate, followed by an exact check."""
from algebra3 import *
import numpy as np
import warnings
from scipy.optimize import linprog,OptimizeWarning
from math import sqrt
warnings.filterwarnings('ignore',category=OptimizeWarning)
t=1/sqrt(7)
def raw():
    return np.fromfile('basis.i8',np.int8).reshape(-1,64)
def mat():
    V=raw();return np.sign(V)*np.take(np.array([0,1,t,t*t,t**3]),np.abs(V))
def solve(y,A,extra=None,must=True,verbose=False):
    n=A.shape[1]-1;z=y[1:]/y[0];J=np.r_[np.eye(n),-np.eye(n)]
    if extra is not None:J=np.vstack([J,extra[:,1:]])
    found=set();indices=[]
    def grow(q,k):
        scores=A @ np.r_[0.,q]
        ix=np.argpartition(scores,len(scores)-k)[-k:]
        for i in ix:
            if i not in found:found.add(i);indices.append(i)
        return scores.max()
    grow(z,245)
    for it in range(80):
        V=np.vstack((J,A[indices,1:]))
        r=linprog(np.ones(len(V)),A_eq=V.T,b_eq=z,method="highs-ds",options={"threads":1,"primal_feasibility_tolerance":1e-9,"dual_feasibility_tolerance":1e-9})
        assert r.success,r.message
        v=r.eqlin.marginals;old=len(indices)
        if not must and r.fun<1-1.e-7:break
        sup=grow(v,96)
        if verbose:print('iter',it,len(V),r.fun,sup,r.fun/max(1,sup),flush=True)
        if sup<=1+1e-8 or len(indices)==old:break
    return r.fun,np.r_[0,v],r.x,indices[:old],len(J)
def div(x,y):
    a,b=x;c,d=y
    t=c*c-7*d*d
    v,j=divmod(a*c-7*b*d,t);w,k=divmod(b*c-a*d,t)
    assert j==k==0
    return (v,w)
def exact(U,B,inds,get=vcol):
    m=len(inds);V=[get(k,B)for k in inds]
    a=[[v[j]for v in V]+[U[j]]for j in range(1,len(U))]
    scale=E
    for i in range(m):
        r=next(j for j in range(i,len(a))if a[j][i]!=O)
        a[r],a[i]=a[i],a[r];p=a[i][i]
        for j in range(i+1,len(a)):
            for k in range(i+1,m+1):
                a[j][k]=div(sub(prod(p,a[j][k]),prod(a[i][k],a[j][i])),scale)
            a[j][i]=O
        scale=p
    if sign(scale)<0:scale=scl(-1,scale)
    weights=[O]*m
    for j in reversed(range(m)):
        z=prod(a[j][-1],scale)
        for k in range(j+1,m):z=sub(z,prod(a[j][k],weights[k]))
        weights[j]=div(z,a[j][j])
    g=gcd(*scale,*(t for w in weights for t in w))
    return [[x//g for x in scale]]+[[int(j),a//g,b//g] for j,(a,b) in zip(inds,weights)]
def real(u):
    v=np.array([a+sqrt(7)*b for a,b in u]);return v/v[0]

from functools import lru_cache
@lru_cache(maxsize=1)
def basis():return mat()
def recover(u,B):
    q,h,w,idx,n=solve(real(u),basis())
    assert n==126
    inds=[int(j) if j<n else int(idx[j-n])+n for j in np.flatnonzero(w>1.e-10)]
    cert=exact(u,B,inds)
    check(u,B,cert)
    return cert
