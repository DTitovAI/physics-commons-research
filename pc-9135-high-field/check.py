"""Finite consistency tests for the two comparisons. Python 3.9+ standard library."""
from math import pi,cosh,tanh,atanh,exp,log,log1p,sinh,sqrt
import cmath
from random import Random
rng=Random(9135)
def close(x,y,tol=2.e-10):
    assert abs(x-y)<=tol*(1+abs(y)),(x,y)
def rnd():return cmath.exp(2j*pi*rng.random())*sqrt(rng.random())
def delta(z):return 1-abs(z)**2
def phi(z,t):return (z+t)/(1+z.conjugate()*t)
def f(z):return 1+z*(2j-z**2)
angles=[cmath.exp(2j*pi*k/256) for k in range(256)]
for x in [0j,0.3j,.86-.32j,.99999]:
    for s in [0.01,0.4,0.73,0.89]:
        mean=sum(delta(phi(x,s*u))/delta(x) for u in angles)/len(angles)
        close(mean,delta(s)/(1-abs(x*s)**2),2e-9)
        assert mean<=1+2e-9
print('16 angular means passed, including centers near the rim')
# Integrate (6) over a hyperbolic ball via a direct change of variables.
# The radial integral uses Simpson quadrature in |t|^2, with no reproduction
# formula in the integrand. These examples include nonintegral powers.
def partial_kernel(x,s,lmb):
    N=100
    def angular(v):
        total=0j
        for u in angles:
            t=u*sqrt(v)
            y=phi(x,t)
            jac=(delta(x)/abs(1+x.conjugate()*t)**2)**2
            total+=f(y)*delta(y)**(2*lmb-2)*jac/(1-x*y.conjugate())**(2*lmb)
        return total/len(angles)
    return (2*lmb-1)*s**2/(3*N)*sum(
        (1 if j in (0,N) else 2 if j%2==0 else 4)*angular(j*s*s/N)
        for j in range(N+1))
for x in (0j,.55+.21j,.925j):
    for s,lmb in ((.4,1.45),(.32,3.87),(.17,8.1)):
        actual=partial_kernel(x,s,lmb)
        target=f(x)*(1-delta(s)**(2*lmb-1))
        close(actual,target,3e-9)
        assert abs(actual-f(x)*(1-delta(s)**(2*lmb)))>1e-5
print('9 disk kernel quadratures passed and detected the wrong radial exponent')
betas=(.07,.25,.5,.86,1.,1.25,2.,5.)
for b in betas:
    for j in range(100):
        alpha=rng.choice((100.,1000.,100000.))
        w,a=rnd(),rnd()*3
        t=w/sqrt(alpha)
        z=.97*rnd()
        y=phi(z,t)
        logder=log(delta(z))-2*cmath.log(1+z.conjugate()*t)
        close(delta(y),delta(t)*exp(logder.real))
        logamp=alpha*log(delta(y))+b*log(abs(f(w+a)))-(
             2*a.conjugate()*w+abs(a)**2+alpha*logder).real
        exact=alpha*log1p(-abs(t)**2)+abs(w)**2-abs(w+a)**2+b*log(abs(f(w+a)))
        close(logamp,exact,1e-8)
        close(delta(y)*delta(z)/abs(1-y*z.conjugate())**2,
              1/cosh(atanh(abs(t)))**2)
        q=2*b
        vals=[rng.random()**4 for _ in range(12)]
        if q<=1:assert sum(vals)**q<=sum(v**q for v in vals)+1e-12
        else:assert sum(vals)**q<=len(vals)**(q-1)*sum(v**q for v in vals)+1e-12
print('800 disk covariance, translation, distance and moment tests passed')
for alpha in (1e5,1e12,1e24):
    L=alpha**.2
    R=alpha**(2/9)
    close(L**4/alpha,1/L)
    close(R**4/alpha,R**(-.5))
    for v in (.25,1.,3.):
        r=tanh(v/sqrt(alpha))
        close(pi*alpha*r*r/delta(r),pi*alpha*sinh(v/sqrt(alpha))**2)
# log(cosh T) evaluated without overflow to test the inner-radius ratio.
def disklog(T):return T+log1p(exp(-2*T))-log(2.)
for h in (.1,1.,2.):
    ratios=[disklog(T-h)/disklog(T) for T in (4.,40.,400.,40000.)]
    assert all(0<x<y<1 for x,y in zip(ratios,ratios[1:]))
    assert ratios[-1]>.9999
print('Area, inner radius and rate checks passed. Limit and uniformity require the proof.')
