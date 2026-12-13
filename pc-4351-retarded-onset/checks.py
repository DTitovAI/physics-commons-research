"""Rational certificates for (5) and (7). Run with Python 3.9+."""
from fractions import Fraction as R
from math import factorial, isqrt

assert __debug__
unit = 10**18

def lo(x):
    return R((x*unit).__floor__(), unit)

def hi(x):
    return -lo(-x)

def arctan_inv(n):
    # Consecutive alternating partial sums, 20 and 21 terms.
    x = R(1, n)
    v = sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(20))
    return v, v+x**41/41

a0, a1 = arctan_inv(5)
b0, b1 = arctan_inv(239)
pi0, pi1 = lo(16*a0-4*b1), hi(16*a1-4*b0)

def cosh_pair(x, y):
    assert 0 < x <= y <= 2
    def trunc(z):
        return sum(z**(2*k)/factorial(2*k) for k in range(15))
    # From degree 30 on, the ratio of successive terms is < 1/2.
    return lo(trunc(x)), hi(trunc(y)+2*y**30/factorial(30))

def log_small(v):
    assert 1 <= v <= 2
    x = (v-1)/(v+1)
    n = 25
    s = 2*sum(x**(2*k+1)/(2*k+1) for k in range(n))
    return lo(s), hi(s+2*x**(2*n+1)/((2*n+1)*(1-x*x)))

def ln(v):
    assert v >= 1
    k = 0
    while v > 2:
        v /= 2
        k += 1
    c, d = log_small(R(2))
    e, f = log_small(v)
    return k*c+e, k*d+f

def root_floor(x):
    return R(isqrt(int(unit*unit*x)),unit)

rows = [(1,100,R(8,5),R(8),R(1,25),2216,2310,2),
        (2,16,R(7,5),R(21,5),R(1,50),3132,3210,13),
        (3,8,R(13,10),R(7,2),R(1,20),4485,4773,49),
        (4,5,R(5,4),R(3),R(1,25),5924,6176,4)]

for d, n, a, c, loss, ceiling, floor, gap in rows:
    u,v = pi0/n, pi1/n
    (A,Ah),(B,Bh),(C,Ch) = [cosh_pair(t*u,t*v) for t in (1,a,c)]
    assert 1 < A <= Ah < B <= Bh < C <= Ch
    # Numerator bound enlarges A and shrinks B. Denominator uses A low, C high.
    q = max(R(1),ln(4*(B+Ah)/(B-Ah))[1]/ln((Ch+A)/(Ch-A))[0])
    # (c/J)^(d/2) = [c^2 h^2/(A+B-2)]^(d/4)
    base = (c*u)**2/(Ah+Bh-2)
    assert base > 1
    f = 1+R(19,21)*(root_floor(root_floor(base**d))-1)
    margin = (1-loss)*f-q
    assert 1000*q < ceiling and 1000*f > floor and 1000*margin > gap
    print(f"d={d} b/t0={n} Q < {ceiling}/1000 F > {floor}/1000 "
          f"margin > {gap}/1000")
print("All interval comparisons passed using integer / rational arithmetic.")
