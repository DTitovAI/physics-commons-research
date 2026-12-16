"""Numerical stress tests of intermediate identities, t=A=1."""
import numpy as np
from functools import reduce


def green(L):
    m = 3*L
    a = np.arange(1,m+1)*np.pi/(m+1)
    lam = 2-2*np.cos(a)
    V = np.sqrt(2/(m+1))*np.sin(np.outer(np.arange(L+1,2*L+1),a))
    q = np.kron(V,V)
    z = np.sqrt(2/(m+1))*np.sin((m//2)*a)
    weights = np.sum(z**2/(lam[:,None,None]+lam[None,:,None]+lam),axis=2)
    G = (q*weights.ravel())@q.T
    assert np.linalg.eigvalsh(G).min()>0 and G.min()>0
    # The largest sum over any k entries in a row bounds the sparse norm.
    ratio = np.max(np.sort(G,axis=1)[:,::-1].cumsum(axis=1)/np.sqrt(np.arange(1,L*L+1)))
    print('L', L, 'L min(G), minimum row sum/L, max row sum on k sites/sqrt(k)',
          *(f'{x:.6f}' for x in [G.min()*L,G.sum(1).min()/L,ratio]))
    assert G.min()*L > 0.005 and ratio < 1
    if L == 2:
        D = 2*np.eye(m)-np.eye(m,k=1)-np.eye(m,k=-1)
        I = np.eye(m)
        h = sum(reduce(np.kron,[D if i==j else I for i in range(3)]) for j in range(3))
        inds = [(m*i+j)*m+m//2-1 for i in range(L,2*L) for j in range(L,2*L)]
        R = np.eye(m**3)[:,inds]
        A = np.linalg.solve(np.linalg.cholesky(h),R)
        assert np.max(abs(A.T@A-G))<1e-12
        P = A@np.linalg.solve(G,A.T)
        assert np.max(abs(P@P-P)) < 1e-12
    return G


def frozen(G,sig):
    # A finite check of reflected forces at J=0.01. No extrapolation.
    X = np.array([[0,1],[1,0]])
    Z = np.diag([1,-1])
    Y = 1j*X@Z
    S = np.array([sig*reduce(np.kron,[Z if (i^j) in (0,3) else Y for j in range(4)])
                  for i in range(4)])
    F = S+np.array([sig*v*reduce(np.kron,[X if i==j else np.eye(2) for j in range(4)])
                    for i,v in enumerate([.04,-.03,.02,-.05])])
    b = np.ones(4)
    for iteration in range(30):
        m = 2*G@b
        H = -sig*.01*S.sum(0)-np.einsum('i,ijk->jk',m,F)
        vals,U = np.linalg.eigh(H)
        assert vals[4]>vals[3]+.5
        P = U[:,:4]@U[:,:4].conj().T
        fb = np.einsum('ij,kji->k',P,F).real/4
        if np.max(abs(fb-b))<1e-13:
            break
        b = fb
    assert np.max(abs(fb-b)) < 1e-12
    assert abs((P@H).trace().real/4 - vals[:4].mean()) < 1e-12
    assert np.max(abs(np.einsum('ij,kji->k',P,F-b[:,None,None]*np.eye(16)))) < 1e-11
    print('sign',sig,'force residual < 1e-12, frozen band width',f'{np.ptp(vals[:4]):.8f}')


if __name__ == '__main__':
    for L in (2,4,6,8,12,16):
        G = green(L)
        if L==2:
            for sign in (1,-1):
                frozen(G,sign)
