"""Finite checks of local identities and exponents. No external dependencies."""
from fractions import Fraction as F
from math import exp,log,log1p,pi,sqrt
from random import Random
import cmath
def close(x,y,tol=2.e-11):
    assert abs(x-y)<=tol*(1.+abs(y)),(x,y)

rng=Random(9136)
betas=(0.07,0.25,0.5,0.99,1.,1.25,2.,4.,8.)
count=0
for b in betas:
    for _ in range(120):
        a=complex(rng.uniform(-1,1),rng.uniform(-1,1))
        w=complex(rng.uniform(-1,1),rng.uniform(-1,1))
        def p(z):return 1+z+1j*z**2-0.2*z**4
        n=rng.choice([10**3,10**5,10**9])
        # Normalized round sphere. rho(0)=1/pi, phi=log(1+|z|^2)/2.
        z=w*sqrt(2/(b*n))
        phi=log1p(abs(z)**2)/2
        v=p(w+a)*cmath.exp(-(2*a.conjugate()*w+abs(a)**2)/b)
        amp=abs(v)**b*exp(-b*n*phi)
        rhs=abs(p(w+a))**b*exp(-abs(w+a)**2)
        close(amp,exp(abs(w)**2-b*n*phi)*rhs)
        assert abs(abs(w)**2-b*n*phi)<=abs(w)**4/(b*n)+1.e-12
        area=abs(z)**2/(1+abs(z)**2)
        close(area,2*abs(w)**2/(b*n+2*abs(w)**2))
        count+=1
print(count,'translated polynomials, local scales and disk areas passed')
# The one-zero round sphere has |section|^2=t uniform in [0,1].
# Integrate t^(beta/2), t^beta and minimize over the scalar.
for b in map(lambda x:F(str(x)),betas):
    first=1/(1+b/2)
    second=1/(1+b)
    assert 1-first**2/second==b*b/(b+2)**2
print('Exact one-point sphere values at 9 exponents passed')
for beta in betas:
    alpha=min(beta,1.)
    q=2*beta
    for _ in range(150):
        ms=[10**rng.uniform(-6,6) for j in range(60)]
        weights=[exp(-0.03*j) for j in range(60)]
        lhs=sum(w*m for w,m in zip(weights,ms))**q
        rhs=(sum((w*m)**q for w,m in zip(weights,ms)) if q<=1 else
            sum(weights)**(q-1)*sum(w*m**q for w,m in zip(weights,ms)))
        assert lhs<=rhs*(1+1e-10)
        t=10**rng.uniform(-5,5)
        d=rng.random()
        u=rng.choice([-d,d])
        assert (exp(u)*t-1)**2 <= (1+60*d)*(t-1)**2+60*d
    for A in (1e6,1e12,1e24):
        L=A**(2/3)
        s=sqrt(L)
        close(s**(-alpha),A**(-alpha/3))
        assert L/A<=A**(-alpha/3)*(1+1e-12)
        R=A**(1/8)
        close(R**(-alpha/3),A**(-alpha/24))
        close(R**3/sqrt(A),A**(-1/8))
print('1350 finite power-sum and distortion tests passed, including powers below one')
# A constant polynomial on a disk gives an explicit upper bound
# by optimizing its scale. It is not a check of the plane optimum.
for R in (0.1,0.5,1.,2.,4.):
    moment=lambda k:(1-exp(-k*R**2))/(k*R**2)
    t=moment(1)/moment(2)
    cost=1-moment(1)**2/moment(2)
    m=30000
    midpoint=sum((t*exp(-R**2*(i+0.5)/m)-1)**2 for i in range(m))/m
    close(midpoint,cost,2.e-8)
print('Disk normalization and rate balances passed. No infinite-size claim is tested numerically.')
