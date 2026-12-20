"""Separate checks of the two sharp constructions and the reflected majorant. NumPy."""
import numpy as np
from math import sqrt, sinh, cosh, tanh, log, pi, acosh
rng=np.random.default_rng(5536)
def unit(n):
    z=rng.normal(size=n)+1j*rng.normal(size=n)
    return z/np.linalg.norm(z)
for d in (2,3,4,5):
    N=d*d-1
    W=np.array([np.roll(np.diag(np.exp(2j*pi*k*np.arange(d)/d)),j,axis=0)
                for j in range(d) for k in range(d) if j or k])
    T=np.zeros((d,N+1,d,N+1),complex)
    T[:,1:,:,0]=W.transpose(1,0,2)/sqrt(N)
    T=T.reshape(d*(N+1),-1)
    V=1j*(T-T.conj().T)
    assert abs(np.linalg.norm(V,2)-1)<1e-11
    def apply(a,b):
        return np.einsum('pqij,ir,js->prqs',V.reshape(d,N+1,d,N+1),a,b).reshape(d*a.shape[1],-1)
    a=np.eye(d)/sqrt(d)
    b=np.eye(N+1)[:,0:1]
    P=np.kron(a.ravel()[:,None],b.T)
    Q=-1j*apply(a,b)
    assert abs(np.linalg.norm(Q,'nuc')-sqrt(N))<1e-11
    for _ in range(15):
        y=apply(unit(d*(d+1)).reshape(d,-1),unit((N+1)*3).reshape(N+1,-1))
        assert np.linalg.norm(y,'nuc')<=sqrt(N)+1e-10
    dt=1.e-7
    def spin(x,y):
        return (x*np.cos(dt)-y*np.sin(dt))*P+(x*np.sin(dt)+y*np.cos(dt))*Q
    first=2*log(np.linalg.norm(spin(1,0),'nuc'))/dt
    last=2*log(np.linalg.norm(spin(1,-sqrt(N)),2))/dt
    assert max(abs(first-2*sqrt(N)),abs(last-2*sqrt(N)))<4e-6
    print("Weyl d",d,"target %.7f, differences < 4e-6"%(2*sqrt(N)))
# Dual bound and a direct path calculation for chosen cap ratios, v=1.
for t in [0,.01,.3,.65,.9,.975,.999]:
    def L(y):return np.sinh(t*y)/t if t else y
    l,r=0.,12.
    for _ in range(70):
        m=(l+r)/2
        if L(m)*tanh(m)>cosh(t*m):r=m
        else:l=m
    for z in [.01,.2,1.,3.,7.]:
        h=r+z
        mu=cosh(t*h)/sinh(h)
        nu=L(h)-mu*cosh(h)
        b=cosh(t*h)/cosh(h)
        a=nu/(L(h)-b*sinh(h))
        Y=np.linspace(0,9*h,27001)
        X=(Y+h)%(4*h)-h
        X=np.minimum(X,2*h-X)
        G=a*(L(X)-b*np.sinh(X))
        assert np.max(abs(G))<=nu+1e-9
        assert np.max(abs(L(Y)-G)/np.cosh(Y)-mu)<1e-10
        w=(np.arange(8000)+.5)*pi/h
        coeff=2*a*cosh(t*h)/h*(1/(t*t+w*w)-1/(1+w*w))
        assert min(coeff)>0 and abs(coeff.sum()-nu)<1e-8*max(1,nu)
    print("t %.3f: 5 widths, 27001 points per width, 8000 harmonics checked"%t)
# A finite ladder with exact integer level sizes and alpha=1.
for m in (2,8,32,128):
    h=log(4)
    B=np.diag(np.ones(m)/2,1)
    A=B-B.T
    assert np.linalg.norm(A,2)<=1+1e-12
    p=np.ones(m+1)/sqrt(m+1)
    rate=-2*np.dot(p*(2*np.log(p)-2*np.arange(m+1)*h),A @ p)
    assert abs(abs(rate)-2*h*m/(m+1))<1e-10
print("finite ladder K=17/8: path derivative verified at 4 lengths")
