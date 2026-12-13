"""Independent numerical checks on low rows, the time profile, and wall constants.
None of these comparisons substitutes for the ball certificate or the proofs.
"""
from numpy.polynomial.legendre import Legendre
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import quad
import certify as c
import thermal as t

assert __debug__
z,weights=roots_legendre(220)
m=weights[:,None]/2
U=1-z[:,None]**2
d=1/40
def images(z,time):
    # Free heat convolution of (1-y^2) times the Gaussian by conditioning.
    a=d*d/2
    b=a+2*time/500
    val=0.
    for i in range(-6,7):
        r=z-2*i
        y2=(r*a/b)**2+a*(b-a)/b
        val+=(-1)**i*(1-y2)*np.exp(-r*r/(2*b))
    return .1*val/(np.sqrt(2*np.pi*b)*(1-a))

def basis(j,N):
    v=[]
    h=[]
    for i in range(N):
        p=Legendre.basis(2*i+j+2).integ(2,lbnd=-1)
        v.append(p)
        l=2*i+j
        if l==0: h.append(Legendre.basis(0))
        elif l==1: h.append(Legendre.basis(1))
        else: h.append(Legendre.basis(l-1).integ(lbnd=-1))
    ev=lambda w:np.array([p(z) for p in w]).T
    return ev(v),ev([p.deriv() for p in v]),ev([p.deriv(2) for p in v]),ev(h),ev([p.deriv() for p in h])

def check(j,n,i):
    q=t.TIMES[i]/100
    k=n/2
    deg=t.DEG[i]
    x=np.cos((np.arange(deg+1)+.5)*np.pi/(deg+1))
    coef=np.polynomial.chebyshev.chebfit(x,images(x,q),deg)
    beta=np.polynomial.chebyshev.chebval(z,coef)[:,None]
    diff=np.max(abs(images(z,q)[:,None]-beta))
    r=t.SIZES[i]
    M,L,H,G=c.form(c.A(n)/2,j,r)
    block=H*t.legendre_weight(t.heat(i)[1],2*r+4)*G
    n0=c.N
    ix=list(range(n0))+list(range(r,r+n0))
    raw=np.array(c.sub(L,ix,ix).tolist(),dtype=complex)
    raw[n0:,:n0]=3j*k*np.array(c.sub(block,range(n0),range(n0)).tolist(),dtype=float)
    f,u,uz,h,hz=basis(j,n0)
    w=-1j*k*f
    m0=np.zeros_like(f)
    a=np.stack([np.c_[u,m0],np.c_[w,m0],np.c_[m0,h]])
    az=np.stack([np.c_[uz,m0],np.c_[-1j*k*u,m0],np.c_[m0,hz]])
    drift=-1j*k*U*a
    drift[0]+=2*z[:,None]*a[1]
    drift[1]+=a[2]/3
    drift[2]-=3*beta*a[1]
    mat=lambda x,y: sum(b.conj().T@(m*r) for b,r in zip(x,y))
    energy=mat(a,a)
    weak=mat(a,drift)-(mat(az,az)+k*k*energy)/500
    mass=np.array(c.sub(M,ix,ix).tolist(),dtype=complex)
    err=max(np.max(abs(raw-weak)),np.max(abs(mass-energy)))
    assert diff<2.2e-5 and err<1e-9,(diff,err)
    return diff,err

def fold(e):
    # One quadratic wall with a=2. Two equiprobable scalar shifts +/- 1.
    # Integrate subject to both parcels lying in [0,1].
    H=2*e
    def inner(r):
        x=min(1-r,H/(np.sqrt(r*r+H)+r))
        return H*x-r*x*x-x**3/3
    exact=quad(inner,0,1,epsabs=1e-28,epsrel=1e-11,points=[np.sqrt(H),np.sqrt(1-H)])[0]/8
    leading=(.75+.5*np.log(2/e))/8
    return abs(exact/e**2-leading)

values=[check(j,n,i) for j in (0,1) for n in (1,7,50) for i in (0,9,22)]
print("18 direct low-block comparisons. Max sampled gradient and weak-matrix errors",np.max(values,axis=0))
r=[fold(10.**(-i)) for i in (3,5,7,9)]
print("One-wall finite-part errors",*[float(x) for x in r])
assert r[-1]<1.e-8 and max(x/y for x,y in zip(r[1:],r[:-1]))<.04
