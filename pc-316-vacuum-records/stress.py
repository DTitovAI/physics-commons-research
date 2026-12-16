"""Stress tests of the module identities, vacuum effect, record gap and filter bound."""
from math import asin, cos, sqrt
import numpy as np
from check import pure, near, ket, b

rng=np.random.default_rng(7316)
def complex_array(*shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)
def unit(n):
    x=complex_array(n)
    return x/np.linalg.norm(x)
def contraction(n):
    M=complex_array(n,n)
    return M/np.linalg.norm(M,ord=2)
def adj(M):
    return M.conj().T
def J(A,X):
    return A@X+X@A
def c(A,B):
    return A@B-B@A
def halves(A,B):
    return c(A,A@B)/2
def odd(A,B):
    return (B-A@B@A)/2
I=np.eye(2)
U=np.kron(np.diag([1,-1]),I)
V=np.kron(np.array([[0,1],[1,0]]),I)
for _ in range(150):
    B,C,X=[contraction(4) for _ in range(3)]
    near(J(B,J(C,X))-J(C,J(B,X)),c(c(B,C),X))
    x=odd(U,B)
    y=odd(V,B-x)
    a=B-x-y
    near(c(a,U),0)
    near(c(a,V),0)
    near(B,halves(U,x)+halves(V,y)+halves(V,U)@halves(V,U@a))
    # Kadison cross estimate for a unital positive mixture involving transpose.
    delta=10**rng.uniform(-8,-.1)
    phi=lambda Z:(1-delta/2)*Z+(delta/2)*Z.T
    D=(B+adj(B))/2
    E=(X+adj(X))/2
    assert np.linalg.norm(phi(J(D,E))-J(phi(D),phi(E)),2) <= 2*sqrt(3*delta)+1e-11
print("150 Pauli splits, Jordan commutators and non-CP perturbation tests passed")

for n in [2,3,4]:
    for _ in range(120):
        isom=np.linalg.qr(complex_array(4*n,n))[0]
        K=np.array([np.kron(np.eye(n),part) for part in isom.reshape(4,n,n)])
        H=np.eye(n*n)
        near(sum(adj(M)@M for M in K),H)
        O=unit(n*n)
        amp=lambda v: np.array([np.vdot(v,M@v) for M in K])
        a=amp(O)
        e=a/np.linalg.norm(a)
        D=sum(ej.conjugate()*M for ej,M in zip(e,K))
        T=(H-(D+adj(D))/2)/2
        B=np.kron(contraction(n),np.eye(n))
        near(c(B,T),0)
        near(np.array([M@B@O for M in K]),np.array([B@M@O for M in K]))
        q=1-np.linalg.norm(a)**2
        near(np.vdot(O,T@O),b(q))
        assert np.linalg.eigvalsh(T)[0]>=-1e-12 and np.linalg.eigvalsh(T)[-1]<=1+1e-12
        probs=[]
        t=[]
        for v in (unit(n*n),unit(n*n)):
            t.append(np.vdot(v,T@v).real)
            probs.append(sum(np.linalg.norm(M@v)**2 for M in K[:2]))
            assert t[-1]+1e-12 >= b(1-np.linalg.norm(amp(v))**2)
        gap=abs(probs[0]-probs[1])
        assert sum(t)/2+1e-12 >= (1-cos(asin(gap)/2))/2
        u=B@O
        p=np.linalg.norm(u)**2
        v=u/sqrt(p)
        assert p*(1-np.linalg.norm(amp(v))**2) <= q*np.linalg.norm(B,2)**2+1e-12
        assert b(1-np.linalg.norm(amp(v))**2)*p <= np.linalg.norm(B,2)**2*b(q)+1e-12
print("360 local instruments passed reconstruction, effect, event and remote-filter tests")

# Commutative exterior and a real cyclic vacuum permit transpose.
i=np.eye(2)
omega=pure(np.array([1,1])/sqrt(2))
rho=pure(np.array([1,1j])/sqrt(2))
near(omega.T,omega)
near(np.diag(rho.T),np.diag(rho))
near(np.trace(rho.T@rho),0)
print("Abelian exterior transpose counterexample passed")
