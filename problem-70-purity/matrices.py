"""Dense finite-dimensional diagnostics for (3), (4) and the rotation. No proof by sampling."""
import numpy as np
from numpy.linalg import norm,eigh,eigvalsh
from itertools import combinations
if not __debug__: raise RuntimeError("enable assertions")
rng=np.random.default_rng(701229)
def mm(x,y):return np.einsum("ij,jk->ik",x,y,optimize=False)
def rand(n):
    x=rng.normal(size=n)+1j*rng.normal(size=n)
    return x/norm(x)
def proj(x):return np.outer(x,x.conj())
def pt(W,m,n):return W.reshape(m,n,m,n).transpose(2,1,0,3).reshape(m*n,m*n)
def wedge(v,w):return (np.kron(v,w)-np.kron(w,v))/np.sqrt(2.)
def check(W,m,n):
    N=m*n
    d=1-norm(W)**2
    assert abs(np.trace(W)-1)<1e-10 and d>=-1e-10
    ev,t=eigh(W)
    lam,x=ev[-1],t[:,-1]
    u=t[:,:-1]
    a=x.reshape(m,n)
    H = mm(a, a.conj().T)
    K = mm(a.T, a.conj())
    h=eigvalsh(H)[-1]
    Z=np.column_stack([wedge(x,v) for v in u.T]+[wedge(v,w) for v,w in combinations(u.T,2)])
    R = mm(Z.conj().T, Z.reshape(m, n, m, n, -1).transpose(2, 1, 0, 3, 4).reshape(N * N, -1))
    J = mm(mm(Z.conj().T, np.kron(W, W)), Z)
    assert norm(mm(R, R) - np.eye(len(R))) < 1e-10
    assert norm(R[:N - 1, :N - 1] - mm(mm(u.conj().T, np.kron(H, np.eye(n)) - np.kron(np.eye(m), K)), u)) < 1e-10
    D = mm(J, R) + mm(R, J)
    assert norm(D)<=np.sqrt(2)*d+1e-10
    y=norm(ev[:-1])
    assert y*(lam*np.sqrt(max(0.,1-h*h))-y/np.sqrt(2))<=norm(D[N-1:,:N-1])+1e-10
    # Test the normalization and rotation on arbitrary coordinates.
    p=W[0,0].real
    if p<1e-8:return
    e=np.eye(N)[0]
    mask=(np.arange(N)//n>0)&(np.arange(N)%n>0)
    v=W[:,0]*mask
    w=pt(W,m,n)[:,0]*mask
    k=p+norm(v)**2/p
    xi=np.sqrt(k)*e+w/np.sqrt(k)
    V=np.eye(N,dtype=complex)
    if norm(v)>1e-12:
        u=v/norm(v)
        V+=(np.sqrt(p/k)-1)*(proj(e)+proj(u))+(np.outer(u,e)-np.outer(e,u.conj()))*norm(v)/np.sqrt(k*p)
    S=pt(proj(w),m,n)/k
    D0 = mm(mm(V, pt(proj(xi), m, n)), V.conj().T)
    err = norm(mm(mm(V, S), V.conj().T) - S)
    assert err<=np.sqrt(2)*norm(v)*norm(w)**2/(k*np.sqrt(p*k))+1e-10
    r=norm(xi)**2
    assert abs(r*norm(W-D0/r)**2-norm(W-D0)**2+(1-r)*(1-r-d))<1e-9
count=0
for m,n in [(2,2),(2,3),(3,3),(3,4),(4,3),(4,4)]:
    N=m*n
    for j in range(20):
        A=proj(rand(N))
        B=pt(proj(rand(N)),m,n)
        s=[0,.00001,.003,.009,.02,.3,.5,1][j%8]
        C=s*B+(1-s)*A
        for W in [C,pt(C,m,n)]:
            check(W,m,n)
            count+=1
# Choi map in 3 x 3 and convex combinations with pure partial transposes.
W=np.zeros((9,9),complex)
for i in range(3):
    W[3*i+(i+1)%3,3*i+(i+1)%3]=1
    for j in range(3):W[4*i,4*j]=1 if i==j else -1
for s in [0,.01,.1,.5,1]:
    A=s*W/6+(1-s)*pt(proj(rand(9)),3,3)
    for Y in [A,pt(A,3,3)]:
        check(Y,3,3)
        count+=1
print("Finite checks of the exterior compression and rotation identities passed for",count,"matrices.")
