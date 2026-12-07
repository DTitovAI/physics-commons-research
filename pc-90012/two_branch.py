"""A finite-budget, one-decision strategy, tested by the nonlinear moment dynamics.
Deterministic integrations, with exact probabilities of the Gaussian branches.
"""
import numpy as np
from scipy.special import ndtr
from scipy.integrate import solve_ivp
from verify import grid, make, coefficient

T=2.
b=1.
eta=.8
cap=.2
lam,e,g,G=make(T)
t,w=grid(b,T,80)
m=(w*e(t))@e(t)
c=(w*e(t))@np.exp(b-t)/m
def psi(t): return np.exp(b-t)-c*e(t)
h2=w@psi(t)**2
def integ(ode,x,a,z):
    data=solve_ivp(ode,(a,z),x,method='DOP853',rtol=4e-13,atol=3e-16)
    assert data.success
    return data.y[:,-1]
# Compute <psi, Q psi> by a causal convolution
def quadratic(t,v): return [psi(t)-v[0],2*psi(t)*v[0]]
q=lam*h2-integ(quadratic,[0.,0.],b,T)[1]
r,d=grid(0,b,80)
V=d@(np.exp(r-b)*g(r)**2)
p=2*ndtr(-1.)
M=2*np.exp(-.5)/np.sqrt(2*np.pi) # E[(Z^2-1) 1{|Z|>1}]
lin=2*eta*V*(2*M)*h2
a=lin/(2*q)
opt=a*lin-a*a*q
print('T=2 eta=0.8 b=1 cap=0.2')
print('one-decision predicted gain/B^2 = %.12g, optimal = %.12g'%(opt,eta**2*coefficient(T,64)))
assert 0<opt<eta**2*coefficient(T,64)
def finite(B):
    delta=np.sqrt(B)
    # v=conditional X variance minus vacuum, y=unconditional variance of X mean
    # pvar=conditional P variance minus vacuum. Pump is deterministic to b.
    def before(t,state):
        v,y,pvar=state
        pump=delta*e(t)
        return [-v+2*pump*(1+v)-eta*v*v,(-1+2*pump)*y+eta*v*v,
                -pvar-2*pump*(1+pvar)]
    v,y,pvar=integ(before,[0.,0.,0.],0.,b)
    norm=np.sqrt(m/(m+B*a*a*h2))
    # X^2 and P^2 below denote conditional-group expectations minus 1.
    def after(sign):
        def u(t):return e(t) if sign==0 else norm*(e(t)+delta*sign*a*psi(t))
        assert abs(w@u(t)**2-m)<1e-13
        assert delta*(e(T/2)+delta*a*(1+abs(c)*e(T/2)))<cap
        assert e(T)>delta*a*(1+abs(c)*e(T/2))
        def ode(t,st):
            X2,P2,j=st
            pump=delta*u(t)
            return [-X2+2*pump*(1+X2),-P2-2*pump*(1+P2),pump*(X2-P2)/2]
        start=v+y if sign==0 else v+y*(1+sign*M/(p if sign==1 else 1-p))
        return integ(ode,[start,pvar,0.],b,T)[2]
    return (p*after(1)+(1-p)*after(-1)-after(0))/B**2
for B in [.03,.01,.003,.001,.0003,.0001,.00003,.00001]:
    out=finite(B)
    print('B=%.6g  finite gain vs principal pump / B^2 = %.12g  relative error=%.5g'%(B,out,out/opt-1))
assert abs(out/opt-1)<.02
