"""PC-2621. Cross-check using full energy-independent open matrices. Requires NumPy."""
import numpy as np
from math import sin,cos,sinh,cosh,pi,log,sqrt,atan2
import cmath as cm
assert __debug__
def c(E):return .01j+.1/(E-20)
def g(E):return 2*(E-29)/(E-30)
def shift(n):return np.diag(np.ones(n-1),1)
def build(N,M,s):
    I=np.eye(N*M);O=np.zeros_like(I)
    X=np.kron(shift(N),np.eye(M));Y=np.kron(np.eye(N),shift(M))
    B=np.kron(np.eye(N),np.diag([1.]+[0.]*(M-1)))
    def P(t):return 2*X+.5*X.T+4*t*(X@X)
    def D(h):return h*Y+(1/h)*Y.T-2*I+s*B
    pi0=P(.01j);d0=D(2)
    res=[.4*(X@X)@(1j*I+D(g(20))/20),-.5*(I+P(c(29))/20)@Y.T,2*(I+P(c(30))/20)@Y]
    F=1j*pi0+d0+(pi0@d0)/20
    H=np.block([[F,*res],[I,20*I,O,O],[I,O,29*I,O],[I,O,O,30*I]])
    for E in [0,4-3j,-1+2j]:
        p=P(c(E));d=D(g(E))
        assert np.max(abs(F+sum(R/(E-v) for R,v in zip(res,[20,29,30]))-(1j*p+d+p@d/20)))<1e-13
    return H,res

def horizontal(u,E):
    r=1.
    for _ in range(14):r=1/cm.sqrt(1+c(E)*u*r)
    b=-c(E)*r**3
    lam=u/r-c(E)*r*r
    assert abs(r-1)<.025 and abs(b)<.022
    assert abs(r*r*(1+c(E)*u*r)-1)<1.e-13
    return lam,r,b

def qlabel(N,a,E):
    # Isolated root in the phase disk, here solved by fixed-point iteration.
    L=N+1; k=a*pi/L
    for _ in range(16):
        lam,r,b=horizontal(2*cm.cos(k),E)
        k=(a*pi+(-1)**a*cm.asin(b*cm.sin((L+1)*k)-b**(L+1)*cm.sin(k)))/L
    lam,r,b=horizontal(2*cm.cos(k),E)
    assert abs(k*L-a*pi)<.1
    assert abs(cm.sin(L*k)-b*cm.sin((L+1)*k)+b**(L+1)*cm.sin(k))<1e-11
    assert abs(lam-horizontal(2*cos(a*pi/L),E)[0])<.22/L
    j=np.arange(1,N+1)
    v=r**j*(np.sin(k*j)-cm.sin(L*k)*(b**(L-j)-b**L*np.cos(k*j))/(1-b**L*cm.cos(L*k)))
    return lam,v

def continuum(u,d):
    E=0j
    for _ in range(12):E=d+(1j+d/20)*horizontal(u,E)[0]
    assert abs(E-(d+(1j+d/20)*horizontal(u,E)[0]))<1.e-12
    return E

def sample(N,M,s):
    H,res=build(N,M,s)
    A=shift(M);J=A+A.T-2*np.eye(M);J[0,0]+=s
    ds=np.linalg.eigvalsh(J)
    assert np.count_nonzero(ds>1e-12)==int(s>1+1/M+1e-12)
    exact=[];evan=0;mx=0.
    for d in ds:
        l=np.arange(1,M+1)
        if d>1e-12:
            kap=np.arccosh(1+d/2)
            W=np.sinh((M+1-l)*kap)
            assert abs(sinh((M+1)*kap)/sinh(M*kap)-s)<1.e-10
            evan+=N
        elif d< -1.e-12:
            q=np.arccos(1+d/2)
            W=np.sin((M+1-l)*q)
        else:W=M+1.-l
        assert np.max(abs(J@W-d*W))<1.e-10
        for a in range(1,N+1):
            E=0j
            for _ in range(10):
                E=d+(1j+d/20)*qlabel(N,a,E)[0]
            lam,V=qlabel(N,a,E)
            assert abs(E-d-(1j+d/20)*lam)<1.e-12
            assert abs(E-continuum(2*cos(a*pi/(N+1)),d))<.24/(N+1)
            exact.append(E)
            j=np.arange(1,N+1)
            x=np.kron(V*2.**(-j),W*g(E)**(-l))
            y=np.kron(V[::-1]*2.**j,W*g(E)**l)
            xr=np.hstack([x]+[x/(E-p) for p in (20,29,30)])
            yl=np.hstack([y]+[y@R/(E-p) for R,p in zip(res,(20,29,30))])
            for z,t in [(xr,H@xr),(yl,yl@H)]:
                mx=max(mx,np.linalg.norm(t-E*z)/np.linalg.norm(z))
    assert mx<1e-10 and evan==N*int(s>1+1/M+1e-12)
    vals=np.linalg.eigvals(H);inside=vals[abs(vals)<9]
    assert len(inside)==len(exact)==N*M
    err=abs(np.array(exact)[:,None]-inside[None,:])
    assert len(set(err.argmin(axis=1)))==N*M
    discrepancy=err.min(axis=1).max()
    assert discrepancy<5e-7
    print('%dx%d s=%.6g: %d energies, %d evanescent, dense match <5e-7, left/right residuals <1e-10'%(N,M,s,N*M,evan))

def crossover(M,xi):
    s=1+xi/M
    def bisect(f,a,b):
        fa=f(a);fb=f(b)
        assert fa*fb<=0
        for _ in range(55):
            mid=(a+b)/2
            if f(mid)*fa>0:a=mid
            else:b=mid
        return (a+b)/2
    if xi>1:
        x=bisect(lambda z:z/np.tanh(z)-xi,.0001,8.)
        t=bisect(lambda z:cosh(z/M)+sinh(z/M)/np.tanh(z)-s,.0001,8.)
        return x*x,(2*M*sinh(t/(2*M)))**2
    x=bisect(lambda z:z/np.tan(z)-xi,.0001,pi-.0001)
    t=bisect(lambda z:cos(z/M)+sin(z/M)/np.tan(z)-s,.0001,pi-.0001)
    return -x*x,-(2*M*sin(t/(2*M)))**2

def run():
    for z in [(3,4,0.),(4,3,1.5),(4,6,1.),(5,10,1.09),(5,10,1.1),(5,10,1.11),(6,5,2.)]:
        sample(*z)
    rng=np.random.default_rng(2621)
    for _ in range(900):
        u,v=rng.uniform(-2,2,2);d,t=rng.uniform(-4,1,2)
        A=continuum(u,d);B=continuum(v,t)
        ratio=abs(A-B)/abs(u-v+1j*(d-t))
        assert .69<ratio<1.31
        lam,r,b=horizontal(u,A)
        if abs(u)>.1:assert abs(r.imag)>1.e-6
        k=np.arccos(u/2)
        for z in [r*cm.exp(1j*k), r*cm.exp(-1j*k),r/b]:
            assert abs(z+1/z+c(A)*z*z-lam)<1.e-10
    print('900 sampled label pairs, physical phase and cubic tests passed')
    for s in [1.01,1.2,1.5,2.]:
        xx=np.linspace(-2.,2.,41)
        d=(s-1)**2/s
        ed=np.array([continuum(u,d) for u in xx])
        bulk=np.array([continuum(u,t) for u in xx for t in np.linspace(-4,0,31)])
        gap=abs(ed[:,None]-bulk[None,:]).min()
        assert .69*d<gap<1.31*d
        print('s %.2f sampled distance/d* = %.6f (finite grid only)'%(s,gap/d))
    for xi in [-1.,.5,1.5,2.]:
        tests=[crossover(M,xi) for M in (32,128,512,2048)]
        error=[abs(v-w) for v,w in tests]
        assert all(b<a for a,b in zip(error,error[1:])) and error[-1]<.005
        print('xi=%g  M^2 d_max, M=2048: %.6f, limit %.6f'%(xi,tests[-1][1],tests[-1][0]))
    print('PASS')
if __name__=='__main__':run()
