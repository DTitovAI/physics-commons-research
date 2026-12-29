"""Finite-dimensional stress tests for the constrained distance formula."""
import numpy as np
from functools import reduce
from numpy.linalg import norm, eigvalsh, eigh, svd
from math import sqrt
rng = np.random.default_rng(976)
def mul(*args):
    def product(x,y):
        z=np.einsum('ij,jk->ik',x,y,optimize=False)
        assert np.all(np.isfinite(z))
        return z
    return reduce(product,args)
def rnd(n, m):
    return rng.normal(size=(n,m)) + 1j*rng.normal(size=(n,m))

def complete(A, j):
    # C/sqrt(2) projects onto the upper block. A is 2n by n.
    m,n=A.shape
    _,s,vh=svd(A,full_matrices=False)
    d=s[-j]
    X=vh.conj().T[:,-j:]
    if d < 1.e-13: return np.zeros_like(A),d,X
    V=np.vstack([X,np.zeros((m-n,j),complex)])
    T=mul(A,X)/d
    B=mul(V.conj().T,T)
    assert norm(B-B.conj().T)<1.e-10
    lam,U=eigh(B)
    assert np.max(abs(lam))<=1+1.e-10
    r=np.sqrt(np.maximum(0,1-lam**2))
    inv=np.zeros_like(r)
    inv[r>1.e-7]=1/r[r>1.e-7]
    Y=mul(T-mul(V,B),U,np.diag(inv),U.conj().T)
    assert norm(Y,2)<1+1.e-8
    N=T-mul(V,B)
    Z=mul(V,B,V.conj().T)+mul(N,V.conj().T)+mul(V,N.conj().T)-mul(Y,B,Y.conj().T)
    return d*Z[:,:n],d,X

def readings(A):
    m,n=A.shape
    assert m==2*n
    return np.minimum(sqrt(2)*eigvalsh(A[:n])[n//2:n//2+2],
                      sqrt(2)*svd(A,compute_uv=False)[::-1][:2])

def trial(A):
    m,n=A.shape
    for j in (1,2):
        E,d,X=complete(A,j)
        assert norm(mul(A-E,X))<1.e-8
        assert abs(norm(E,2)-d)<1.e-8
        assert norm(E[:n]-E[:n].conj().T)<1.e-8
        assert sum(svd(E,compute_uv=False)>1.e-8)<=2*j
        assert readings(A-E)[j-1]<1.e-8

if __name__=='__main__':
    reps=0
    for n in (4,6,10,16):
        trial(np.zeros((2*n,n),complex))
        trial(np.vstack([np.eye(n),np.zeros((n,n))]))
        trial(np.vstack([np.diag(np.arange(n)),np.zeros((n,n))]))
        for _ in range(100):
            M=rnd(n,n)
            A=np.vstack([(M+M.conj().T)/2,rnd(n,n)])
            trial(A)
            B=rnd(n,n)
            T=np.vstack([(B+B.conj().T)/2,rnd(n,n)])*0.1
            assert max(abs(readings(A+T)-readings(A)))<=sqrt(2)*norm(T,2)+1.e-9
            reps+=1
    print('Random complex matrices',reps,'additional degenerate cases',12)
    print('Two distances, ranks, exact-kernel test, Hermitian constraint and stability passed')
