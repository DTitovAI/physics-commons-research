"""Finite adversarial checks independent of the entropy derivative implementation."""
import numpy as np
import math as m
from check import L, root
rng=np.random.default_rng(5536)
def mat(n):
    return rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
def basis(n):
    return np.linalg.qr(mat(n))[0]
def entropy(s,a):
    p=s*s
    return -p@np.log(p) if a==1 else np.log(np.sum(p**a))/(1-a)
cases=0
for d,e,z,b in [(2,2,2,3),(3,2,3,2),(2,4,2,2)]:
    # d,e are interacting dimensions, z,b are spectator dimensions.
    A,B=d*z,e*b
    N=min(A,B)
    for _ in range(12):
        h=mat(d*e)
        h=(h+h.conj().T)/2
        vals,Q=np.linalg.eigh(h)
        v=max(abs(vals))
        f,g=basis(A)[:,:N],basis(B)[:,:N]
        def apply(H,X):
            return np.einsum('pqrs,risj->piqj',H.reshape(d,e,d,e),X.reshape(d,z,e,b)).reshape(A,B)
        C=np.stack([np.outer(f[:,i],g[:,i]) for i in range(N)])
        M=np.array([[np.vdot(x,apply(h,y)) for y in C] for x in C])
        assert np.linalg.norm(M-M.conj().T)<1.e-11
        S=np.max(abs(M).sum(axis=0))
        w=min(v,S)
        assert S<=v*min(d,e)+1e-10
        lamb=rng.uniform(.08,1,N)
        lamb/=np.linalg.norm(lamb)
        if cases==0:lamb[:]=1/m.sqrt(N)
        Y=np.einsum('i,ijk->jk',lamb,C)
        def evol(z):
            U=(Q*np.exp(-1j*z*vals))@Q.conj().T
            return np.linalg.svd(apply(U,Y),compute_uv=False)
        delta=2e-6/v
        plus,minus=evol(delta),evol(-delta)
        for a in [.6,.8,1,1.35,2.,7.]:
            t=abs(1-1/a)
            x=lamb**a
            x/=np.linalg.norm(x)
            y=np.log(x[:,None]/x[None,:])
            lt=y if not t else np.sinh(t*y)/t
            rate=2*abs(np.sum(np.outer(x,x)*M.imag*lt))
            direct=abs(entropy(plus,a)-entropy(minus,a))/(2*delta)
            assert abs(direct-rate)<2.e-7*v
            optimum=root(t)
            assert rate<=2*S*L(t,optimum)/m.cosh(optimum)+1.e-10
            assert rate<=2*w*L(t,m.asinh(S/w))+1.e-10
            cases+=1
print(cases,'complex Hamiltonian derivative checks with two local spectators')
# Mixed sign frequencies. Verify the uncompressed matrix at finite multiplicities.
for sizes in ([1,2,4,8,16,32],[2,3,5,9,14,23],[3,3,4,5,6,8]):
    n=sum(sizes)
    Z=np.zeros((n,6))
    for j in range(6):
        Z[sum(sizes[:j]):sum(sizes[:j+1]),j]=1/m.sqrt(sizes[j])
    c=[.55,-.19,.21]
    B=np.zeros((6,6),complex)
    for j,p in enumerate(c,1):
        B+=.5j*p*(np.eye(6,k=j)-np.eye(6,k=-j))
    V=Z@B@Z.T
    assert max(abs(np.linalg.eigvalsh(V)))<=sum(map(abs,c))+1e-12
    x=Z@np.full(6,1/m.sqrt(6))
    y=np.log(x[:,None]/x[None,:])
    for t in (0,.3,.73):
        full=(np.outer(x,x)*V.imag*(y if not t else np.sinh(t*y)/t)).sum()
        reduced=sum(p*L(t,.5*m.log(sizes[i+j]/sizes[i]))/6 for j,p in enumerate(c,1) for i in range(6-j))
        assert abs(full-reduced)<1e-13
    col=max(sum(abs(p)*m.sqrt(sizes[i+j]/sizes[i])/2 for j,p in list(enumerate(c,1))+[(-j,p) for j,p in enumerate(c,1)] if 0<=i+j<6) for i in range(6))
    assert abs(col-max(abs(V).sum(axis=0)))<1e-12
print('three signed multi-frequency realizations and nine objectives, full vs compressed')
