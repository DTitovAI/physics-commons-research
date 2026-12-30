"""Finite checks by directly recomputing the PGM on each list."""
import numpy as np
from itertools import combinations
from math import comb,sqrt
rng=np.random.default_rng(91387)
def adj(A):
    return A.conj().T
def root(A,inverse=False):
    w,U=np.linalg.eigh((A+adj(A))/2)
    assert w.min()>-1.e-9
    r=np.sqrt(np.maximum(w,0))
    r[w<1.e-11]=0
    if inverse:
        r[r>0]=1/r[r>0]
    return (U*r)@adj(U)
def test(Q,X,Y,N,mode):
    G=np.kron(Q,X)+np.kron(np.eye(len(Q))-Q,Y)
    d=len(G)//N
    G=G/np.trace(G).real
    V=root(G)
    A=[adj(v)@v for v in np.split(V,N)]
    assert np.allclose(Q@Q,Q)
    def error(S):
        T=sum(A[i] for i in S)
        H=root(T,True)
        val=np.trace(T).real-sum(np.trace(A[i]@H@A[i]@H).real for i in S)
        ix=np.concatenate([np.arange(i*d,(i+1)*d) for i in S])
        Z=root(G[np.ix_(ix,ix)])
        for j in range(len(S)):
            Z[d*j:d*(j+1),d*j:d*(j+1)]=0
        assert abs(val-np.linalg.norm(Z)**2)<1e-8
        return val
    e=error(range(N))
    dif=root(Y)-root(X)
    D=len(Q)//N
    data=np.concatenate([np.linalg.eigvalsh(Q[i*D:(i+1)*D,i*D:(i+1)*D]) for i in range(N)])
    m=(data**2*(1-data)).sum()/(data*(1-data)).sum()
    assert m>=1/N-1.e-9
    count=0
    for k in range(2,N):
        c=(1+sqrt(1-k/N))**2
        e2=sum(error(s) for s in combinations(range(N),k))/comb(N-2,k-2)
        count+=comb(N,k)
        assert c*e2>=e-1e-8
        if mode=='sharp': assert abs(c*e2-e)<1.e-8
        if mode=='ordered':
            t=m+(1-m)*(k-1)/(N-1)
            f=np.trace(dif@(root(Y)-root((1-t)*Y+t*X))).real/t
            r=(np.linalg.norm(dif)**2/f)**2
            assert r<=c+1.e-8 and r*e2>=e-1.e-8
    return count
def rnd(r,c):
    return rng.normal(size=(r,c))+1j*rng.normal(size=(r,c))
def psd(r):
    Z=rnd(r,r)
    return Z@adj(Z)+.3*np.eye(r)
def run():
    counts=dict(sharp=0,ordered=0,incomparable=0)
    for N in range(3,8):
        counts['sharp']+=test(np.ones((N,N))/N,np.diag([0.,3.]),np.diag([2.,3.]),N,'sharp')
        for j in range(3):
            X=psd(3)
            Y=X+psd(3)
            U=np.linalg.qr(rnd(2*N,N-1))[0]
            counts['ordered']+=test(U@adj(U),X,Y,N,'ordered')
            v=rnd(N,1); v/=np.linalg.norm(v)
            w=rnd(N,1); w/=np.linalg.norm(w)
            Q=np.kron(v@adj(v),np.diag([1.,0.]))+np.kron(w@adj(w),np.diag([0.,1.]))
            X=np.array([[5.,.5],[.5,1.]])
            Y=np.diag([4.,2.])
            counts['incomparable']+=test(Q,X,Y,N,'incomparable')
    v=np.sqrt(np.array([.5,1/3,1/6]))
    for s,mode in ((2.,'ordered'),(5.,'incomparable')):
        counts[mode]+=test(np.outer(v,v),np.array([[s,.5],[.5,1.]]),np.diag([4.,2.]),3,mode)
    print("NumPy",np.__version__)
    print("Lists by test family:",counts)
    print("Total proper lists:",sum(counts.values()))
    print("PASS (finite diagnostics only)")
if __name__=='__main__':
    run()
