"""Internal checks for PC-15168. The proof is independent of this script.
Exact arithmetic for certificate inequalities. Floating-point geometry only
tests representative identities, directions, and one counterfactual.
"""
from fractions import Fraction as Q
from math import acosh, cosh, sinh, cos, sin, pi, sqrt, tanh, tan, exp, isclose

assert __debug__
# t = sqrt(p) >= 100. Coefficients refer to a polynomial in t-100.
def positive(c):
    assert c[0] > 0 and all(x >= 0 for x in c)

def poly(a, b, c):
    return [10000*a + 100*b + c, 200*a+b, a]

lo, hi = Q(3), Q(22, 7)
assert 1 - (hi/10000)**2 / 2 > Q(9,10)
assert Q(9,10) / hi > Q(1,4)
positive(poly(Q(1,2)-1/lo, 0, -1))
L0 = 2500
assert L0**2/4 > 512 and Q(1,L0**2) * 16 < 1
assert 1+Q(1,L0**4) < 2
assert 1 + 8*2 == 17
D = 18
assert 2**2*2*4 < 6**2
positive(poly(0, 2/hi, -1-2*D))
assert 200/hi-1 > 62 and 5000+20+12000/lo == 9020
positive(poly(Q(1,2), -(D+2)*6/lo, -D-2))
assert Q(3,16) < Q(1,4)
assert Q(16*16+1,2*16) < Q(L0**2,8)
print('Exact scalar checks passed for every integer p >= 10000.')
print('Counting lemma: 17+1, polar cross-check: 17+1.')
print('Endpoint p = 10000: > 62 packing pairs required per new center, <= 36 on average.')
print('Coverage per removed center at p = 10000: 10000 required, < 9020 on average.')

def near(a,b):
    assert isclose(a,b,rel_tol=1e-9,abs_tol=2e-13),(a,b)
def geometry(p):
    C = 1/tan(pi/p)
    R = acosh(C)
    # Inradius from a different angle of the reflection triangle.
    r = acosh(cos(pi/4)/sin(pi/p))
    near(cosh(2*r), C*C)
    assert r<R<2*r and exp(r)>exp(R)/2
    a=2/sqrt(p)
    assert cos(a)>tanh(R/2)/tanh(2*r)
    for fraction in (1e-5,0.2,0.8,1):
        s=fraction*R
        # Evaluate cosh(d)-cosh(2r), with the first difference factored.
        assert cosh(2*r)*2*sinh(s/2)**2 < sinh(2*r)*sinh(s)*cos(a)
    h=0.01
    assert cosh(h)*C > C
    assert cosh(h)*C-sinh(h)*sinh(R)*cos(2*pi/5)<C
    # Five incident faces would leave an extra disk covering the ray.
    assert 2*exp(-r/2)<6/sqrt(p)
for p in (10000,10001,12345,65536,10**6,10**9): geometry(p)
print('Six sample geometries checked, including odd p. Five-valent negative control detected.')
# Upper half-plane distance / upward cone, using explicit geodesic coordinates.
for d in (0.1,1.,3.,6.):
    for k in range(101):
        a=pi*k/100
        t=1/(cosh(d)-sinh(d)*cos(a))
        u=t*sinh(d)*sin(a)
        near((u*u+t*t+1)/(2*t),cosh(d))
        if t>=1:assert a<=2*exp(-d/2)
print('404 half-plane samples checked. These samples are diagnostics only.')

