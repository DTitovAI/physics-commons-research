"""Propose finite corrections. Every matrix is checked anew by certify.py."""
import numpy as np
from scipy import linalg as la

N=15
def propose(k,j):
    n=2*N+14
    idx=np.arange(n)
    D=np.diag(1/(2*idx+1))
    I=np.diag(1/(2*idx[:-1]+1),-1)-np.diag(1/(2*idx[1:]+1),1)
    Z=np.diag((idx[:-1]+1)/(2*idx[:-1]+1),-1)+np.diag(idx[1:]/(2*idx[1:]+1),1)
    U=np.eye(n)-Z@Z
    beta=.088*(U@U)
    w=np.eye(n)[:,j+2:2*N+j+2:2]
    a=I@w
    f=I@a
    c=np.zeros_like(f)
    c[:,1:]=np.eye(n)[:,j+1:2*N+j-1:2]
    if j: c[0,0]=1
    h=I@c
    if not j: h[0,0]=1
    v=a.T@D@a+k*k*f.T@D@f
    t=h.T@D@h
    M=la.block_diag(v,t)
    diff=la.block_diag(w.T@D@w+2*k*k*a.T@D@a+k**4*f.T@D@f,c.T@D@c+k*k*t)
    L=-.002*diff+1j*k*np.block([[-a.T@D@U@a-k*k*f.T@D@U@f-2*a.T@D@Z@f, f.T@D@h/3],
                                   [3*h.T@D@beta@f, -h.T@D@U@h]])
    R=la.inv(la.cholesky(M))
    l=R.T@L@R+.005*np.eye(2*N)
    eig,u=la.eigh((l+l.T.conj())/2)
    q=1.22*((u*np.maximum(eig,0))@u.T.conj())
    y=la.solve_continuous_lyapunov(l.T.conj(),-2*q)
    Y=R@((y+y.T.conj())/2+1.e-8*np.eye(2*N))@R.T
    return (Y+Y.T.conj())/2
