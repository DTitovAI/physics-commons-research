"""Diagnostics for PC-91427. Exact moments, spectral ordering, and
independent time-domain checks of the influence and its confluent sign.
Run with Python 3, NumPy and SciPy, without -O.
"""
from fractions import Fraction as F
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.integrate import quad

def group(v):
    b=1+F(5,3)*(1-v)
    w=F(3,5)/(3-b)
    rates=[1,b,3]
    m=[F(1,5),w,F(4,5)-w]
    assert min(m)>=0 and sum(m)==1 and sum(m[1:])==F(4,5)
    assert sum(p*r for p,r in zip(m,rates))==2
    assert sum(p*(r-2)**2 for p,r in zip(m,rates))==v
    assert sum(p*(r-F(9,4))**2 for p,r in zip(m[1:],rates[1:]))==v-F(1,4)
    return [(float(r),float(p),float(i>0)) for i,(r,p) in enumerate(zip(rates,m)) if p]

def gen(atoms):
    n=len(atoms)
    M=np.zeros((n+1,n+1))
    ic=np.zeros(n+1)
    for i,(r,q,l) in enumerate(atoms,1):
        M[0,0]-=q*r/2
        M[0,i]=q*r/2
        M[i,0]=r
        M[i,i]=-r
        ic[i]=l
    return M,ic

def inspect(atoms):
    M,w=gen(atoms)
    a=min(r for r,q,l in atoms if l>0)
    weights=np.sqrt([2]+[q for _,q,_ in atoms])
    S=M*weights[:,None]/weights[None,:]
    assert np.allclose(S,S.T)
    lambdas,V=np.linalg.eigh(-S)
    rates=lambdas[1:]
    fcoef=-rates*V[0,1:]*(V[:,1:].T@(w*weights))/weights[0]
    assert fcoef[0]<0 and fcoef[-1]>0
    assert np.all(np.diff(np.sign(fcoef))>=0)
    f=lambda t: fcoef@np.exp(-t*rates)
    P=lambda t:(V[0]**2)@np.exp(-t*lambdas)
    T=brentq(lambda t:fcoef@np.exp(-t*(rates-rates[0])),0,100)
    assert abs((M@expm(T*M)@w)[0])<1e-11
    assert (expm(T*M)@w)[0]>4/15
    assert min(f(t) for t in np.linspace(0,T,51)[:-1])>0
    # Independent kernel evaluation for K at rates at or below a.
    def K(r,t):
        return P(t)-quad(lambda z:r*np.exp(-r*(t-z))*P(z),0,t)[0]
    assert K(a,T)>-1e-11
    assert all(K(a,t)>0 for t in np.linspace(0,T,25)[:-1])

    # d/d epsilon of the exact ODE after adding mass epsilon at a new rate.
    # The linearized star has an extra test reservoir of zero base weight.
    def response(r,l):
        A,z=gen(atoms+[(r,0,l)])
        n=len(z)
        J=np.zeros((n,n))
        J[0,-1]=r/2
        J[0,0]=-r/2
        Z=np.block([[A,J],[np.zeros_like(A),A]])
        return (expm(T*Z)@np.r_[np.zeros(n),z])[0]
    def influence(r,l):
        def A(t):
            return quad(lambda u:f(u)*P(t-u),0,t,epsabs=2e-13)[0]
        return .5*quad(lambda t:r*np.exp(-r*(T-t))*(l*P(t)-A(t)),0,T,epsabs=2e-13)[0]
    for r in (1.,a,2.51,3.):
        for l in (0,1):
            assert abs(response(r,l)-influence(r,l))<4e-11
    h=.00005
    def dr(r,l):
        return (response(r+h,l)-response(r-h,l))/(2*h)
    # test g[x,x,y,y] via endpoint values and independent derivatives
    for l in (0,1):
        x,y=a,3.
        sign=(dr(x,l)+dr(y,l)-2*(response(y,l)-response(x,l))/(y-x))/(y-x)**2
        assert (2*l-1)*sign>1e-7
    return T,(expm(T*M)@w)[0]-4/15

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    for i in range(250,1000):group(F(i,1000))
    print('750 exact rational variance checks including v=1/4')
    for i in [25,26,32,40,55,70,82,93,96]:
        print('v, peak time, overshoot',i/100,*('%.10g'%t for t in inspect(group(F(i,100)))))
    # Positive overshoot with fractional lag on the lowest rate.
    inspect([(1.,.21,1-0.2/.21),(2.+.21/.79,.79,1.)])
    # A three-rate population with two empty rates and one filled.
    inspect([(1.,.1,0),(1.7,.1,0),(2.1625,.8,1)])
    print('11 finite systems passed. Numerical tests do not prove optimality.')
