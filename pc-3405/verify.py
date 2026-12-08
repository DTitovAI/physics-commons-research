"""Deterministic tests, no inference from simulated trajectories. Python 3 and NumPy."""
from fractions import Fraction as F
import numpy as np
from math import expm1, pi
from itertools import product

def check(a,b,eps=3e-11):
    assert np.max(np.abs(np.asarray(a)-np.asarray(b))) < eps

S=np.array([[0.,1.],[0.,0.]],complex)
X=S+S.T
H=1j*(S.T-S)/2
P=S.T @ S
ground=np.diag([1.,0.]).astype(complex)
tr=np.eye(2).reshape(4)
basis=np.eye(4,dtype=complex).reshape(4,2,2)
def ham(r): return -1j*(H @ r-r @ H)
def jump(r):return S @ r+r @ S.T
def dissipate(r):return S @ r @ S.T-(P @ r+r @ P)/2
def matrix(f):
    return np.column_stack([f(r).reshape(4) for r in basis])
J=matrix(jump)
def generator(b,u):
    return matrix(lambda r:b*dissipate(r)+u*ham(r))
def propagators(A):
    # exp(A) and the average integral of exp(tA), constructed by doubling
    I=np.eye(len(A),dtype=complex)
    E=I.copy()
    Phi=I.copy()
    term=I.copy()
    for k in range(1,36):
        term=term @ (A/16)/k
        E+=term
        Phi+=term/(k+1)
    for _ in range(4):
        Phi=(I+E) @ Phi/2
        E=E @ E
    check(A @ Phi,E-I)
    return E,Phi
def stationary(L):
    y=np.zeros(4,complex)
    y[0]=1.
    D=L.copy()
    D[0]=tr
    s=np.linalg.solve(D,y)
    check(L @ s,0.)
    assert np.min(np.linalg.eigvalsh(s.reshape(2,2)))>-1e-13
    return s
def two_bins(theta,u):
    # Independent instrument calculation on the full four matrix units.
    # Pair moment uses int exp((1-r)L) dr and int exp((t-1)L) dt.
    b=1+theta**2
    L=generator(b,u)
    s=stationary(L)
    E,F1=propagators(L)
    check(E @ s,s)
    full=theta**2*tr @ J @ F1 @ F1 @ J @ s
    x=2*u*b/(b*b+2*u*u)
    p=u*u/(b*b+2*u*u)
    check(s,np.array([1-p,x/2,x/2,p]))
    M=np.array([[-b/2,-2*u],[u/2,-b]],complex)
    _,F2=propagators(M)
    rhs=theta**2*(x*x+(F2 @ F2 @ np.array([2*p-x*x,-p*x]))[0])
    check(full,rhs)
    check(full.imag,0.)
    return full.real
def Q(theta):
    b=1+theta**2
    K=(-expm1(-b/2)/(b/2))**2
    return (2*theta/b)**2*(1-K/2)
def phasor(theta):
    omega=2*pi
    L=generator(1+theta**2,0.)
    amp=np.linalg.solve(1j*omega*np.eye(4)-L,ham(ground).reshape(4))
    check(tr @ amp,0.)
    z=theta*tr @ J @ amp
    check(z,theta/((1+theta**2)/2+1j*omega))
    if theta:
        b=-2*omega*z.real/z.imag
        check(b,1+theta**2)
        check(z*(b/2+1j*omega),theta)
    return z
def equations():
    # Verify the SME drifts and innovations directly on complex density matrices
    # and the coefficient of the mismatch in the Ito population-square drift.
    count=0
    t=np.array([.32,-.61])
    beta=np.array([.4,1.2])
    q=beta @ beta
    b=1+q
    for p,ang,frac,u,xtrue in product(np.linspace(0,1,7),[0,.4,pi],[0,.6,1],[-1.,0.,.7],[-.8,.7]):
        z=frac*np.sqrt(p*(1-p))*np.exp(1j*ang)
        r=np.array([[1-p,z],[z.conjugate(),p]])
        x=2*z.real
        drift=b*dissipate(r)+u*ham(r)
        noise=jump(r)-x*r
        check(np.trace(drift),0.)
        check(np.trace(noise),0.)
        check(drift[1,1],-b*p+u*x/2)
        check(np.trace(X @ drift),-b*x/2+u*(1-2*p))
        check(noise[1,1],-p*x)
        check(np.trace(X @ noise),2*p-x*x)
        Ito=2*p*(drift[1,1]+noise[1,1]*(beta @ (t*xtrue-beta*x)))+q*noise[1,1]**2
        check(Ito,(-2*b+3*q*x*x)*p*p+u*p*x-2*p*p*x*xtrue*(beta @ t))
        count+=1
    print('SME and mismatch identities:',count,'cases')
def support():
    lo,hi=F(4,5),F(5,4)
    slope=lambda t:2*t/(1+t*t)
    assert slope(lo)==slope(hi)==F(40,41)
    assert lo*hi==1 and hi*hi<F(16,9)<2
    assert Q(float(hi))>Q(float(lo))
    assert abs(phasor(float(hi))-phasor(float(lo)))>.05
    print('equal static slope',slope(hi),'different Q %.9f %.9f'%(Q(float(lo)),Q(float(hi))))
    for theta in [-1.3,-1.,-.1,0.,.5,.8,1.,1.25]:
        z=phasor(theta)
        errs=[]
        for u in [1.,.2,.05,.025,.0125,.00625,.003125]:
            v=two_bins(theta,u)
            check(v,two_bins(theta,-u))
            errs.append(abs(v/u**2-Q(theta)))
        if theta:
            assert errs[-1]<4e-5
            assert 3.97<errs[-2]/errs[-1]<4.03
        print('theta=%6.3f  Fourier=%+.7f%+.7fi  last Q error=%.3e'%(theta,z.real,z.imag,errs[-1]))
    # Verify the switch in geometric sums with exact rational exponents.
    for alpha,target in [(F(1,4),(1,0)),(F(1,3),(1,-1)),(F(1,2),(0,-1)),(F(2,3),(-1,-1))]:
        rates=[1-k*alpha for k in (2,4)]
        assert tuple(int(r>0)-int(r<0) for r in rates)==target
    print('growth of S2 and S4 including both boundary exponents OK')
if __name__=='__main__':
    assert __debug__
    equations()
    support()
    print('Finite formula checks passed. Convergence and entropy arguments are analytic.')
