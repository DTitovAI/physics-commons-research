"""Finite consistency checks for the comparison. Python 3.9+ standard library."""
from fractions import Fraction as F
from math import comb, factorial, exp, log, log1p, expm1, sqrt, pi
import cmath
from random import Random

def close(x, y, tol=1.e-11):
    assert abs(x-y) <= tol*(1+abs(y)), (x,y)

rng=Random(11582)
count=0
for n in range(1,33):
    for k in range(n+1):
        # Sphere integral of a squared monomial, by expansion on [0,1].
        area=sum(F((-1)**j*comb(n-k,j),k+j+1) for j in range(n-k+1))
        assert area==F(1,(n+1)*comb(n,k))
        count+=1
    for t in (F(0), F(2,7), F(9,17), F(1)):
        variance=sum(comb(n,k)*(1-t)**(n-k)*t**k for k in range(n+1))
        assert variance==1
print(count,'exact sphere moments and 128 Gaussian point variances passed')
# For n=1 the norm equals 1. With one factor u0 rotated to the pole
# a second unit factor gives squared norm t+(1-t)/2. Its minimum is 1/2.
for n,c in [(1,1.),(2,0.5)]:
    d=(n+1)*exp(-n)/c
    close(log(d),-n-log(c/(n+1)))
    print('d_%d = %.12g' % (n,d))
for _ in range(200):
    n=rng.randrange(1,26)
    m=rng.randrange(1,27)
    w=complex(rng.uniform(-2,2),rng.uniform(-2,2))
    x=abs(w)**2
    a=[complex(rng.uniform(-1,1),rng.uniform(-1,1)) for k in range(n+1)]
    v=sum(c*(w/sqrt(n))**k for k,c in enumerate(a))
    unit=(1+x/n)**(-0.5)
    u=sum(c*unit**(n-k)*(unit*w/sqrt(n))**k for k,c in enumerate(a))
    b=n*log1p(x/n)-m*log1p(x/m)
    close(abs(v)**2/(1+x/m)**m,exp(b)*abs(u)**2)
for d in (10**3,10**6,10**9,10**12):
    L=d**(2/9)
    s=L**0.5
    eta=L**(-0.25)
    for t in (L**4/d,s/L,eta**2,1/(eta*sqrt(L*s))):
        close(t,d**(-1/9))
    for m in (d+1,d*100,d*10**40):
        for radius in (0.1,1.,4.):
            x=(radius*L)**2
            b=d*log1p(x/d)-m*log1p(x/m)
            assert abs(b)<=x*x/d+1e-8
print('200 polynomial transplants, 36 scale comparisons and all four powers passed')
for r in (0.0,0.1,0.7,1.0,1.4,3.0):
    count=16384
    mean=sum(log(abs(r+cmath.exp(2j*pi*(k+0.5)/count))**2)
             for k in range(count))/count
    # The exact midpoint product for even count is r**count+1.
    target=log(max(1.,r*r))
    assert abs(mean-target)<=2*log(2)/count+1.e-10
for k in range(-1200,1201):
    t=10**(k/100.)
    assert 0<=-2*expm1(-t*t)/t<=2
print('Circular mean including equal radii and 2401 scaled derivative samples passed')
print('Internal finite tests only. Convergence is a proof claim.')
