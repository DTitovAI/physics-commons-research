"""Nonseparable short-range perturbations and polynomial Riesz walks."""
import numpy as np
from check import rows, isolated, square, weighted, smin

def perturb(n,k,eps,rng):
    x,y,i=square(n)
    e=0
    for hop in (i,x,y,x.T,y.T):
        c=rng.normal(size=(k,k))+1j*rng.normal(size=(k,k))
        e=e+np.kron(c,hop)
    return eps*e/np.linalg.norm(e,'fro')

def triangle(L):
    sites=[(x,y) for x in range(L+1) for y in range(L+1-x)]
    anchors={}
    for i,(x,y) in enumerate(sites):
        for j,a in enumerate(((x,y),(x+1,y),(x,y+1))):
            anchors.setdefault(a,[]).append(3*i+j)
    d=3*len(sites)
    h=np.zeros((d,d))
    for cells in anchors.values():
        for i in cells:
            for j in cells:
                if i!=j:
                    h[i,j]=1
    w=np.tile([1.,1.125,1.25],len(sites))
    return sites, h*w[:,None]/w[None,:]

def walks(h):
    # 64 terms of (2). In each term j the power range after dz
    # lies in [-j,j+1]. 68 points integrate that polynomial exactly
    # in exact arithmetic. The following numerical check uses floats.
    eye=np.eye(len(h))
    total=0*eye+0j
    for k in range(68):
        z=.5*np.exp(2j*np.pi*k/68)
        a=z*eye-h
        adj=a.conj().T
        rem=eye-adj@a/9
        t=rem
        approx=adj/9
        for _ in range(6):
            approx=approx+t@approx
            t=t@t
        total+=z*approx/68
        assert np.linalg.norm(approx@a-(eye-t))<1e-10
    return total

def test():
    rng=np.random.default_rng(895)
    for n in (3,4,6,7):
        a=rows(n)+perturb(n,2,.001,rng)
        b=isolated(n)+perturb(n,4,.35,rng)
        assert np.min(abs(np.linalg.eigvals(a)))>.125
        assert smin(weighted(a,n))>=.25-.001*72-1e-9
        assert (abs(np.linalg.eigvals(b))<.5).sum()==4
    print("complex mixed perturbations of fixed range: OK")
    for L in (2,4,5):
        sites,h=triangle(L)
        assert (abs(np.linalg.eigvals(h))<.5).sum()==3
        diag=np.diag(walks(h)).reshape(-1,3).sum(axis=1)
        target=[int(t in ((0,0),(L,0),(0,L))) for t in sites]
        assert np.max(abs(diag-target))<.32
        assert list(np.rint(diag.real).astype(int))==target
    print("triangular cuts: rounded vertex traces 1,1,1 and zero elsewhere")

if __name__=="__main__":
    test()
