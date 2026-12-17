"""Finite spectral and Fourier stress tests. No long-time fitting."""
import numpy as np
from itertools import product
from math import sqrt
from fractions import Fraction as F

def det(m):
    # Explicit elimination to avoid reliance on vendor complex det kernels.
    a=m.astype(complex).copy()
    z=1.
    for j in range(len(m)):
        k=j+np.argmax(abs(a[j:,j]))
        if k!=j:
            z=-z
            a[[j,k]]=a[[k,j]]
        assert abs(a[j,j])>1e-12
        z*=a[j,j]
        a[j+1:,j+1:]-=(a[j+1:,j,None]/a[j,j])*a[j,None,j+1:]
    assert np.isfinite(z)
    return z if np.iscomplexobj(m) else z.real

def model(n,g,v,u):
    off=np.ones(n-1)
    off[0]=g
    h=np.diag(off,1)+np.diag(off,-1)
    h[0,0]=v+u
    pre=h.copy()
    h[1:,1:]+=np.eye(n-1)*v
    return pre,h

def thermal(H,beta=0.8,mu=0.11):
    e,x=np.linalg.eigh(H)
    return (x*(1/(1+np.exp(beta*(e-mu)))))@x.T

def basis(h):
    e,x=np.linalg.eigh(h)
    j=[0,len(e)-1]
    return e[j],x[:,j]*np.sign(x[0,j])

def propagator(h,s):
    e,x=np.linalg.eigh(h)
    return (x*np.exp(1j*s*e))@x.T

def channel(n,g,v,u):
    h0,h=model(n,g,v,0.)
    hp=model(n,g,v,u)[1]
    m=g*g-1
    e,X=basis(h)
    ep,Y=basis(hp)
    assert np.max(abs((e-v)-np.array([-1,1])*g*g/sqrt(m)))<2e-12
    assert np.max(abs(X[0]**2-(m-1)/(2*m)))<2e-12
    assert abs(ep[1]-ep[0]-g*g*sqrt(u*u+4*m)/m)<2e-12
    for beta,mu in product([.05,.8,6.],[-1.,0.,.5]):
        assert (X.T@thermal(h0,beta,mu)@X)[0,1]<0
    W=X.T@thermal(h0)@X
    b=W[0,1]*np.prod(X[0])
    D=np.diag([1.]+[0.]*(n-1))
    current=1j*(h@D-D@h)
    assert abs(W[0,1]*(X.T@current@X)[1,0]-1j*(e[1]-e[0])*b)<1e-12
    # Finite proxy for the continuum background. The leading lag
    # coefficient is independent of this proxy.
    P=X@X.T
    Q=np.eye(n)-P
    R=Q@thermal(h-v*np.eye(n))@Q + X@np.diag(np.diag(W))@X.T
    B=W[0,1]*np.outer(X[:,0],X[:,1])
    def det_modes(s):
        U=propagator(h,s)@propagator(hp,-s)
        z=np.exp(2j*np.pi*np.arange(8)/8)
        I=np.eye(n)
        a=[det(I+(R+B*q+B.T/q)@(U-I)) for q in z]
        c=np.fft.fft(a)/8
        assert max(abs(c[2:7]))<2e-12
        return c[1]
    return e[1]-e[0],ep[1]-ep[0],b,det_modes

u=.12
pair=[channel(44,g,v,u) for g,v in [(2.,.2),(sqrt(5),1/3)]]
freq=sum(d[0] for d in pair)
sep=min(abs(freq-i*pair[0][1]-j*pair[1][1]) for i,j in product([-1,0,1],repeat=2))
assert sep>0.001
print("sum frequency %.9f   nearest reverse-order separation %.9f"%(freq,sep))
print("two nonzero density coefficients",*[format(d[2],'.9f') for d in pair])
for lag in [.1,.03,.01,.003]:
    ratio=np.prod([d[3](lag)/(-1j*lag*u*d[2]) for d in pair])
    print("lag %.3f   combination mode / predicted leading term  %.6f %+.6fi"%(lag,ratio.real,ratio.imag))
assert abs(ratio-1)<.02

# Perturb both sites by a conducting bridge. Use exact finite covariance
# minors without fitting frequencies or replacing an infinite-volume limit.
n=42
for hop in [0.,.002,.018]:
    def coupled(shift):
        a,b=[model(n,g,v,shift) for g,v in [(2.,.2),(sqrt(5),1/3)]]
        H=[]
        for x,y in zip(a,b):
            off=np.zeros_like(x)
            off[0,0]=hop
            H.append(np.block([[x,off],[off.T,y]]))
        return H
    initial,h=coupled(0.)
    e,X=np.linalg.eigh(h)
    ep=np.linalg.eigvalsh(coupled(u)[1])
    assert e[1]<-1.8<e[2] and e[-3]<2+1/3<e[-2]
    assert sum(ep[-2:])-sum(ep[:2])>sum(e[-2:])-sum(e[:2])
    L,H=X[:,:2],X[:,-2:]
    D=np.zeros_like(h)
    D[0,0]=D[n,n]=1.
    minor=det(L.T@thermal(initial)@H)*det(H.T@D@L)
    if hop==0:assert abs(minor-pair[0][2]*pair[1][2])<1e-12
    assert abs(minor)>1e-6
    print("bridge %.3f   extreme minor %.10f"%(hop,minor))

# Exact scalar checks for a continuum with two dispersive fields.
# Unit half-line boundary amplitude G(t) = (2/pi) int sin^2 x exp(2it cos x) dx.
# This last check only tests the smallness arithmetic given an L1 bound.
assert 4*3*F(1,100)*F(5)<1
print("spectral, sign, phase and minor checks passed")
