"""Exact checks of the uniform estimates and numerical consistency tests.
Run with Python 3.10+ and NumPy, assertions enabled. All units as in proof.md.
"""
from fractions import Fraction as F
from math import pi
import numpy as np

# All rational bounds below are one-sided bounds on the whole parameter box.
mu = F(1,16)
Tmax = F(1,100)
d = F(3,4)
# Machin's identity, two terms in the positive arctan and one in the negative.
pi_lower = 16*(F(1,5)-F(1,375))-4*F(1,239)
assert 23*pi_lower/96 > d
# Cubic density (32-12x^2+3x^3)/96 decreases on [0,1].
assert -24+9 < 0 and 32-12+3 == 23
K = F(4,3)+mu
M = 1+F(4,3)*mu
delta = F(3,2)*Tmax
E = 1/d+1/d**2
c = K*(mu*M+2*delta)
assert E*c < F(43,100)
mass = E*(1+mu*M)/(1-E*c)
assert mass < F(29,5) and mu*M+c*mass < F(86,100)
assert (1+mu*M+c*mass)/d < 3
assert (4+F(1,4))*Tmax < F(1,2)
bmax = F(17,4)
xmax = bmax*Tmax
assert 3*F(1,4)*bmax**2/(1-xmax) <= 16
assert 3*2*bmax/(1-xmax) <= 30
assert 3*(2+xmax)/(1-xmax) <= 7
assert 2*7+8*Tmax*30+20*Tmax**2*16 <= 17
assert 2*30+F(9,4) <= 63
assert 63*(1+63*Tmax**2) < 64
assert 17 <= 2*9
assert F(1,2)/(1-F(1,2)*Tmax) < 1
print("Exact box bounds: E*c =",E*c,"; mu times envelope integral <=",mass)
print("Time-domain constants and joint-log derivative constants verified.")

def density(x):
    r = np.abs(x)
    return (np.maximum(4-r,0.)**3 - 4*np.maximum(2-r,0.)**3)/96.
def bath(q):
    u,w = np.polynomial.legendre.leggauss(q)
    x = np.concatenate([u+j for j in (-3,-1,1,3)])
    wt = np.tile(w,4)*density(x)
    assert min(wt)>0 and abs(sum(wt)-1)<2e-13
    assert abs(wt @ (x*x)-4/3)<5e-13
    s = np.linspace(0,15,161)
    assert max(abs(np.exp(1j*np.outer(s,x)) @ wt-np.sinc(s/np.pi)**4))<2e-12
    return x,wt

h1 = np.array([[.2,.31-.06j],[.31+.06j,-.19]])
h2 = np.array([[-.24,.14+.23j],[.14-.23j,.29]])
norm = lambda A: np.linalg.norm(A,2)
assert max(norm(h1),norm(h2))<=.5 and norm(h1 @ h2-h2 @ h1)>.08
frac = .43
beta = 3.5
def fermi(x):
    return 1/(1+np.exp(beta*x))
def unit(H,t):
    h,U = np.linalg.eigh(H)
    return (U*np.exp(-1j*t*h)) @ U.conj().T
def period(H1,H2,T):
    return unit(H2,T*(1-frac)) @ unit(H1,T*frac)
def generator(U,T):
    A = U-np.eye(len(U))
    # Logarithm series computed by Horner evaluation.
    assert np.linalg.norm(A,'fro')/np.sqrt(len(A))<.05
    S = A/16
    for j in reversed(range(1,16)):
        S = A/j-A @ S
    K = 1j*S/T
    assert norm(K-K.conj().T)<2e-10
    return .5*(K+K.conj().T)
def equilibrium(H):
    e,V = np.linalg.eigh(H)
    return (V*fermi(e)) @ V.conj().T

def isolated(T):
    U = period(h1,h2,T)
    H = generator(U,T)
    A,B = frac*h1, (1-frac)*h2
    F1 = A+B-.5j*T*(B @ A-A @ B)
    assert norm(H-F1)<1.06*T*T/(1-T)
    assert norm(unit(H,T)-U)<1e-12
    return H
def system(q,T,g,run_times=()):
    x,w = bath(q)
    b = np.kron(np.eye(2),np.diag(x))
    j = np.kron(np.eye(2),np.sqrt(w)[:,None])
    assert norm(j.T @ j-np.eye(2))<1e-12
    def pair(h):
        return np.block([[h,g*j.T],[g*j,b]])
    H = isolated(T)
    U = period(pair(h1),pair(h2),T)
    Kf = generator(U,T)
    e,V = np.linalg.eigh(Kf)
    rows = V[:2,:]
    target = (rows*fermi(e)) @ rows.conj().T
    eq = equilibrium(H)
    static = equilibrium(pair(H))[:2,:2]
    L = beta/4
    L2 = 7*1.203*beta**2/(2*pi**3)
    a = norm(target-eq)
    r = norm(target-static)
    assert r <= g*g*T*T*(9*L+64*L2)+5e-12
    assert a <= g*g*(L2/2+T*T*(9*L+64*L2))+5e-12
    # Check the quadratic divided-difference term by direct spectral summation.
    ev,R = np.linalg.eigh(H)
    f2 = []
    for e0 in ev:
        ff = fermi(e0)
        den = x-e0
        assert min(abs(den))>1.e-7
        f2.append(w @ ((fermi(x)-ff+beta*ff*(1-ff)*den)/(den*den)))
    correction = (R*np.array(f2)) @ R.conj().T
    # The odd zeta(5) sum is less than 1.01 (integral test starting at 3).
    assert norm(static-eq-g*g*correction) <= 2.02*g**4*beta**4/pi**5+1.e-11
    assert norm(U @ ((V*fermi(e)) @ V.conj().T) @ U.conj().T-
                ((V*fermi(e)) @ V.conj().T))<2e-11
    res = []
    for t in run_times:
        assert abs(t/T-round(t/T))<1e-9
        W = (rows*np.exp(-1j*t*e)) @ V.conj().T
        # Sample initially empty. The two independent baths are thermal.
        B = W[:,2:]
        Q = (B*fermi(np.diag(b))) @ B.conj().T
        res.append([norm(W[:,:2]),norm(Q-target)])
    return target,a,r,np.array(res)

# Short period joint logarithm, sign symmetry, finite-contact effect.
T = .01
previous = None
for g in (.25,.125,.0625):
    target,a,r,_ = system(26,T,g)
    negative = system(26,T,-g)[0]
    assert norm(negative-target)<1e-11
    if previous is not None:
        assert 3.5 < previous/a < 4.5
    previous = a
    print("g %.4f, sample shift %.6g, shift from static coupled reference %.5g"%(g,a,r))
# A different Floquet drive period. Hold g fixed, compute F anew.
a1 = system(26,.01,.25)[2]
a2 = system(26,.005,.25)[2]
assert a2>1e-12 and 3.8 < a1/a2 < 4.2
print("Residual at T=.01 and .005:", "%.5g %.5g"%(a1,a2))
times = (0,10,30,60,90)
lo = system(68,T,.25,times)
hi = system(82,T,.25,times)
assert np.max(np.abs(lo[3]-hi[3]))<1e-8
print("Finite bath quadrature comparison at listed times: discrepancy < 1e-8")
for t,(ret,err) in zip(times,hi[3]):
    assert ret <= 3/(1+.25**2*t)+1e-11
    print("t=%2d: return norm %.6f, empty-start covariance discrepancy %.6f"%(t,ret,err))
assert hi[3][-1,1]<.005
# Sidebands are off support. The central coupling has full column rank.
H = isolated(T)
steps = 120
avg = np.zeros_like(h1)
for t in (np.arange(steps)+.5)*T/steps:
    us = unit(h2,max(t-frac*T,0)) @ unit(h1,min(t,frac*T))
    avg += (us @ unit(H,-t))/steps
assert np.linalg.svd(avg,compute_uv=False)[-1]>1-1.5*T
for a in np.linalg.eigvalsh(H):
    assert density(a)>0 and density(a-2*pi/T)==density(a+2*pi/T)==0
    assert abs(fermi(a)/(1-fermi(a))-np.exp(-beta*a))<1e-12
print("Central rate ratio, support, micromotion and divided-difference checks passed.")
# Turning off one channel in a diagonal sample preserves its occupation.
dark = np.diag([.12,-.07,.5]).astype(complex)
dark[0,2]=dark[2,0]=.25
assert abs(unit(dark,90)[1,1])>1-1e-13
print("Control with an uncoupled mode retains memory.")
print("PASS")
