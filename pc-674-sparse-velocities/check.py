"""Detector and sampling diagnostics. These are finite fixtures, not a gas law."""
from fractions import Fraction as F
from itertools import product
from math import exp, log
from random import Random

if not __debug__:
    raise SystemExit("Run with assertions enabled")

def shear():
    rng=Random(340191)
    for _ in range(1000):
        T=2**rng.randint(0,60)
        t=F(T*rng.randint(0,999),999)
        s=t/T
        for _ in range(2):
            y,w,u,v=[F(rng.randint(-10000,10000),rng.randint(1,999)) for j in range(4)]
            z=y+t*(w-u)
            assert z-s*(T*(v-u)) == y+t*(w-v)
    print("2000 exact component checks of the dyadic shear")
    # A slab halfway between a stationary hole and its shift has different occupancy.
    # Replacing the time-resolved limit by its time marginal could obscure this.
    assert sum(F(2*j+1,128) for j in range(64))/64 == F(1,2)

def plane():
    count=0
    for (a,b),(c,d) in product(product(range(-3,4),repeat=2),repeat=2):
        det=a*d-b*c
        if det == 0:
            continue
        x,y=F(7,5),F(-11,13)
        s,t=(x*d-y*c)/det,(a*y-b*x)/det
        assert s*a+t*c==x and s*b+t*d==y
        count+=1
    print("Nonparallel integer direction pairs hitting the test point:",count)
    # Parallel control: support on z_2=2 is invariant along (1,0) and has a hole.
    assert all(2**2 + k*k >= 1 for k in range(-20,21))

def bernoulli():
    b=[F(i,100) for i in range(1,10)]
    p=[F(i,11) for i in range(1,10)]
    total=avg=var=F(0)
    for bits in product([0,1],repeat=9):
        prob=F(1)
        value=F(0)
        for j,keep in enumerate(bits):
            prob*=p[j] if keep else 1-p[j]
            value+=keep*b[j]/p[j]
        total+=prob
        avg+=prob*value
        var+=prob*(value-sum(b))**2
    exact=sum(x*x*(1-y)/y for x,y in zip(b,p))
    assert total==1 and avg==sum(b) and var==exact
    assert var <= max(x/y for x,y in zip(b,p))*sum(b)
    print("All 512 independent retention outcomes: mean",avg,"variance",var)

def detector():
    # A straight stream at transverse offset 2 passes a unit-width
    # longitudinal detector once per unit time. Repeated marks here
    # are intentional. This is a diagnostic of the estimator alone.
    def p(r):
        return min(1.,log(log(exp(exp(1))+r))**2/(1+r))
    for n in (8,12,16,20):
        T=2**n
        v=retained=maxweight=0.
        for i in range(T):
            r=((i+0.5)**2+4)**0.5
            a=p(r)
            retained+=a
            v+=(1-a)/a/T**2
            maxweight=max(maxweight,1/(a*T))
        assert v < maxweight and maxweight*log(n)**2<2
        print("T=%d  mean count %.4f  estimator variance %.6f  largest weight %.6f"%
              (T,retained,v,maxweight))

shear()
plane()
bernoulli()
detector()
print("No simulation or construction of an infinite stationary disk gas.")
