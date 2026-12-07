"""Independent numerical diagnostics for PC-90012, not an official checker."""
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import roots_legendre, ndtr
from scipy.linalg import solve
from functools import lru_cache

@lru_cache(None)
def rule(n):
    return roots_legendre(n)
def grid(a, b, n):
    x, w = rule(n)
    return a + (b-a)*(1+x)/2, w*(b-a)/2
def make(T):
    om=brentq(lambda x:x*math.tan(x*T/2)-1,0,math.pi/T*.999999999,xtol=1e-15)
    lam=2/(1+om*om)
    norm=math.sqrt(T/2+math.sin(om*T)/(2*om))
    def e(t): return np.cos(om*(t-T/2))/norm
    def g(t): return lam/2*(e(t)+om*np.sin(om*(t-T/2))/norm)
    # f(T)=1, f'(T)=-1. The restriction is proportional to e.
    def f(t):
        x=T-t
        return np.cos(om*x)+np.sin(om*x)/om
    def df(t):
        x=T-t
        return -x*np.sin(om*x)+x*np.cos(om*x)/om-np.sin(om*x)/om**2
    def G(s,n=40):
        t,w=grid(s,T,n)
        u=f(t)
        c=(w*u)@df(t)/((w*u)@u)
        v=df(t)-c*u
        x=T-s
        fp=om*np.sin(om*x)-np.cos(om*x)
        dfp=np.sin(om*x)+om*x*np.cos(om*x)+x*np.sin(om*x)
        d=lam/2*(df(s)-dfp-c*(f(s)-fp))-om*lam**2/2*(f(s)-fp)
        return (w*np.exp(s-t))@v/d
    return lam,e,g,G
def coefficient(T,n):
    lam,e,g,G=make(T)
    s,w=grid(0,T,n)
    def V(b):
        r,v=grid(0,b,n)
        return (v*np.exp(r-b))@g(r)**2
    return 4*(w*g(s)**2)@np.array([V(b)*G(b,n) for b in s])
def direct(T,n):
    # No eigenfunction formula, no frequency derivative. Approximate A using
    # piecewise constants, diagonalize globally, solve a constrained system on
    # each future interval. All inner products use Euclidean grid scaling.
    h=T/n
    r=(np.arange(n)+.5)*h
    a=np.exp(-abs(r[:,None]-r[None,:]))*h
    vals,vecs=np.linalg.eigh(a)
    lam,E=vals[-1],vecs[:,-1]
    if E[0]<0:E=-E
    k=np.tril(a,-1)+np.eye(n)*h/2
    g=k@E/np.sqrt(h)
    V=np.tril(a,-1)@(g*g)*np.exp(h/2)
    gb=np.tril(a,-1)@E*np.exp(h/2)/np.sqrt(h)
    result=0.0
    for j,s in enumerate(r-h/2):
        z=np.sqrt(h)*np.exp(s-r[j:])
        m=len(z)
        system=np.zeros((m+1,m+1))
        system[:m,:m]=lam*np.eye(m)-a[j:,j:]
        system[:m,m]=system[m,:m]=E[j:]
        sol=solve(system,np.r_[z,0.],assume_a='sym')
        assert abs(E[j:]@sol[:-1])<2e-11
        result+=4*h*gb[j]**2*V[j]*(z@sol[:-1])
    return lam,result
if __name__=='__main__':
    for T in [.5,1.,2.,5.]:
        lam,e,g,G=make(T)
        a,b=coefficient(T,32),coefficient(T,64)
        assert a>0 and abs(a-b)<2e-11*max(1,b)
        print('T=%g  lambda=%.12g   C/eta^2=%.12g   32-64 difference=%.3g'%(T,lam,b,abs(a-b)))
        for s in np.linspace(.05,.95,13)*T:
            t,w=grid(0,s,40)
            assert abs((w*np.exp(t-s))@e(t)-g(s))<5e-14
            assert G(s)>0
    for T in [1.,2.]:
        a=coefficient(T,64)
        old=None
        for n in [48,96,192,384]:
            l,c=direct(T,n)
            print('matrix T=%g  n=%3d   lambda=%.10f   C/eta^2=%.12g  relative error=%.6g'%(T,n,l,c,c/a-1))
            if old is not None:assert abs(c-a)<abs(old-a)*.6
            old=c
        assert abs(c/a-1)<.012
