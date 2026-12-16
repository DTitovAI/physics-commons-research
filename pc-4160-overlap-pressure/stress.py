"""Countercontrols to overstrong variants of the pressure argument."""
from fractions import Fraction as F
from itertools import product
from math import exp, log, sqrt

# Mixture of two deterministic all-off-diagonal-constant arrays.
# Both separately satisfy (6), and each is unchanged by any finite iid
# resampling reweighting preserving its support and off-diagonal constants.
points = [F(1,5),F(4,5)]
m1 = sum(points)/2
m2 = sum(x*x for x in points)/2
assert 2*m2-(m1*m1+m2)==F(9,100)
print("mixture GG defect for r=2 and f=R12:",m2-m1*m1)

# Diagonal of configuration Gram matrices cannot be replaced by the
# pair constant when computing the pressure. N independent equiprobable
# configurations with Gram matrix c*11' + (1-c)*Id give a useful control.
c=F(1,4)
for n in (8,64,512):
    mu=c+(1-c)/n
    assert (1-mu)/2 == (1-c)*(n-1)/(2*n)
assert (1-c)/2==F(3,8)
print("asymptotic initial pressure slope with diagonal one: 3/8, collapsed diagonal: 0")
# Noncommuting limits for this test family (which lacks stationarity).
# For fixed n, E log Z_m <= sqrt(2*(1-c)*m*log(n)) by the maximum bound.
# At fixed m, the iid lognormal sample mean converges with the inverse
# moment bound in the proof, giving E log Z_m / m -> (1-c)/2.

def lse(xs):
    m=max(xs)
    return m+log(sum(exp(x-m) for x in xs))
tests=0
for logits in product([-4.,0.,3.],repeat=3):
    for h in product([-2.,0.,1.],repeat=3):
        for scale in [0.,1.,1000.]:
            a=[scale*v for v in (2.,-1.,.8)]
            def pressure(v):
                return lse([x+y for x,y in zip(v,a)])-lse(v)
            diff=abs(pressure([x+y for x,y in zip(logits,h)])-pressure(logits))
            assert diff<=max(h)-min(h)+2e-12
            tests+=1
print("fixed-change log-pressure checks",tests)

# A fresh derivation of the transfer exponent using signed feature
# coordinates. For unit vectors at the ends of a diameter the exponent
# can approach 2*s*M^2.
for M in range(1,8):
    for f in product([-1,1],repeat=M):
        for avg in (F(-1), F(-1,3), F(0), F(1,2), F(1)):
            assert (sum(f)-M*avg)**2/2 <= 2*M*M
print("pressure and density checks passed")
