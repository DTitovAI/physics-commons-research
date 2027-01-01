"""Diagnostics for the two examples, standard library only."""
from fractions import Fraction as F
from math import comb, sqrt, prod, pi, tan, sin, sinh, log2
count = 0
for a in [F(1), F(7, 8)]:
    for n in range(2, 42):
        for k in range(2, n+1):
            d = (n+a)*(a-k)*prod(F(j-k, j) for j in range(1, n+1) if j != k)/k
            assert d == (n+a)*(a-k)*F((-1)**(k-1), k*comb(n, k))
            count += 1
print("exact residue slopes", count)
def g(x):
    t = sqrt(abs(x))
    den = t*sin(pi*t) if x>0 else -t*sinh(pi*t)
    return pi/den/(x-2)/(x-3)
for h in range(1, 7):
    n = (4*h+1)**2+1
    k = n//2
    b = abs(g(-k)+g(n)-g(-1))
    rate = log2(comb(n,k))+log2(k*b/((n+1)*(k-1)))
    assert 0.5 < b/abs(g(-1)) < 1.5 and rate > n-2*log2(n+1)-6
    print("N", n, "log2 |(slope+1)/epsilon|, A", round(rate, 3))
for j in (10, 100, 1000):
    J = j+0.5
    def f(u):
        x = J*J+u
        return J*J*(pi*tan(pi*u/(sqrt(x)+J))/(2*sqrt(x))-0.5/x-1/(x-2)-1/(x-3))
    lo, hi = 0.8, 1.2
    assert f(lo)<0<f(hi)
    for _ in range(50):
        mid = (lo+hi)/2
        if f(mid)>0: hi = mid
        else: lo = mid
    print("j",j,"offset for g critical point",round(mid,8))
assert abs(mid-10/pi**2)<1e-4
b,a,d=F(3,4),F(7,8),F(1,32)
assert b<1-F(1,8)
assert 2*(1-a-d)==2*b-1-2*(1-a+d)==F(3,16)
print("L: lower power for coefficient and log correction",F(3,16))
