"""Optional floating-point cross-check of Itô drifts. Requires NumPy.
Full-rank test states with a fixed seed. No trajectories or theorem verification."""
import numpy as np
from functools import reduce
rng=np.random.default_rng(3402)
tr=lambda a:np.trace(a).real
def rnd(d):
    a=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    b=a @ a.T.conj()+d*.5*np.eye(d)
    return b/tr(b)
def kron(*a):return reduce(np.kron,a)
I=np.eye(2)
X,Y,Z=(np.array(t,dtype=complex) for t in (
    [[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]))
def H(a,L):return a @ L+L @ a-2*tr(a @ L)*a
def D(a,L):return L @ a @ L-(L @ L @ a+a @ L @ L)/2
def entropy_drift(a,L):
    p,U=np.linalg.eigh(a)
    B=U.conj().T @ (L-tr(L @ a)*np.eye(len(p))) @ U
    log=np.log(p)
    h=(p[:,None]+p[None,:])*B
    g=np.diag(U.conj().T @ D(a,L) @ U).real
    P=p[:,None]-p[None,:]
    K=np.divide(log[:,None]-log[None,:],P,out=np.diag(1/p),where=P!=0)
    actual=log @ g+.5*np.sum(K*abs(h)**2)
    identity=2*np.sum((p[:,None]*p[None,:])*K*abs(B)**2)
    assert abs(actual-identity)<1e-9
    assert actual<=2*(tr(a @ L @ L)-tr(a @ L)**2)+1e-9
    return actual
def logarithm(x):
    p,U=np.linalg.eigh(x)
    return (U*np.log(p)) @ U.conj().T
# Resolvent integral for the logarithm drift and diffusion of the controller.
nodes,weights=np.polynomial.legendre.leggauss(96)
def log_sde(x,b,h):
    drift=np.zeros_like(x);diff=np.zeros_like(x)
    for q,w in zip(nodes,weights):
        t=(1+q)/(1-q)
        inv=np.linalg.inv(x+t*I)
        c=w*2/(1-q)**2
        drift+=c*(inv @ (b-h @ inv @ h) @ inv)
        diff+=c*(inv @ h @ inv)
    return drift,diff
for m in (2,3,4):
    d=2**m
    def site(p,j):return kron(*[p if i==j else I for i in range(m)])
    S=[sum(site(a,i) for i in range(m)) for a in (X,Y,Z)]
    for _ in range(48):
        a=rnd(d)
        c=S[2]
        entropy_drift(a,c)
        v=tr(a @ c @ c)-tr(a @ c)**2
        dv=sum(tr(D(a,c) @ b @ b)-2*tr(a @ b)*tr(D(a,c) @ b)-tr(H(a,c) @ b)**2 for b in S)
        target=4*sum(tr(a @ b)**2 for b in S[:2])-4*v*v-sum(tr(H(a,c) @ b)**2 for b in S[:2])
        assert abs(dv-target)<1e-9
        # Full first-site measurement drift of D(a||x tensor arbitrary fixed factors).
        x=rnd(2);L=site(Z,0)
        b=D(x,Z)+2*(tr(a @ L)-tr(x @ Z))*H(x,Z)
        db,dh=log_sde(x,b,H(x,Z))
        delta=entropy_drift(a,L)-tr(D(a,L) @ site(logarithm(x),0))
        delta-=tr(a @ site(db,0))+tr(H(a,L) @ site(dh,0))
        # The classical signal entropy rate is half the squared drift difference.
        assert delta+2*(tr(a @ L)-tr(x @ Z))**2 <= 2e-8
print("144 mixed states, M=2,3,4: entropy, shared variance and local record checks passed")
