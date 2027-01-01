"""Diagnostics for the local model. No contact solve on the circle."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F

getcontext().prec = 95
one = D(1)
two = D(2)
K = -two*two.ln()
astar = -K-one

def slope_tests():
    count = 0
    for t in [100, 256, 512, 1000]:
        for j in range(1,101):
            a = F(j,100)
            k = F(-1386,1000)  # expendable rational stand-in
            target = -k-1
            mp = (t*t-(4+a)*t+1)/(2*(t-1)**2)
            raw = t+k-2-2*(t-1)*mp
            assert raw == F(t,t-1)*(a-target+(2+target)/t)
            count += 1
    print("Rational right derivative checks:",count)

def value(T, a, r):
    U = T-2*r.ln()
    R = (T*T+1+a*T)/r-a*T/(r*r)
    def F0(x):
        return x*x*((U-2*x.ln())**2+1) if x else D(0)
    assert 0 < R <= U*U+1
    L, H = D(0), D('.5')
    for _ in range(249):
        u = (L+H)/2
        if F0(1-u)-F0(u) > R:
            L = u
        else:
            H = u
    u = (L+H)/2
    assert abs(F0(1-u)-F0(u)-R) < D('1e-63')
    return r*(K+sum(x*x*(U-2*x.ln()) for x in (u,1-u)))

def run(T, name):
    ac = astar-(2+astar)/T
    a = {'fixed': D('.2'), 'critical': astar-4/T,
         'tiny': ac-(T-1)/T*(-T/10).exp(),
         'above': astar-1/T}[name]
    s0 = T+K-2-(T*T-(4+a)*T+1)/(T-1)
    d = T*(ac-a)/(T-1)
    assert abs(s0+d) < D('1e-87')
    if name == 'above':
        assert a < astar and s0 > 0
        for h in (1/T**2, one/T, D('.5')):
            assert value(T,a,one+h) > T+K
        print(T, name, "positive slope and rise at all three probes")
        return
    assert d > 0
    l = (T/d).ln()
    Q = T+3*l+2*l*l/T
    y = d/Q
    drops = [T+K-value(T,a,one+v*y) for v in (D('.5'),one,D('1.5'))]
    assert drops[1] > max(D(0),drops[0],drops[2])
    if name == 'critical':
        assert value(T,a,one+one/T) > T+K
    print(T, name, "fall / prediction at v=1",f"{2*Q*drops[1]/(d*d):.9f}")

if __name__ == '__main__':
    slope_tests()
    for n in [100, 256, 512]:
        for label in ['fixed','critical','tiny','above']:
            run(D(n), label)
    print("Checks only the two-line pressure formula, not the continuum error.")
