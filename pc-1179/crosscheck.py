"""Rational audit of the contrast, the ODE margins and the printed rounded values."""
from fractions import Fraction as Q
from math import factorial

def negexp(x):
    # Consecutive Taylor polynomials bound exp(-x) for x >= 0 by the signed remainder.
    assert 0 <= x <= 5
    even = sum((-x)**i / factorial(i) for i in range(41))
    return (even-x**41 / factorial(41),even)

def inside(L, endpoints, U):
    assert Q(L) < endpoints[0] <= endpoints[1] < Q(U)

def audit():
    a, mu = 200, Q(1,100)
    eta, ell = Q(1,2), Q(1,2)
    low, high = Q(1,16), Q(1,8)
    t = a*mu
    p, q = negexp(t)
    inside("0.13533528",(p,q),"0.13533529")
    inside("0.86466471",(1-q,1-p),"0.86466472")
    x, y = negexp(mu)
    # z -> exp(-t*(1-z)) is increasing.
    v = (negexp(t*(1-x))[0]-q, negexp(t*(1-y))[1]-p)
    u = ((1-q)/2 + a*mu**2/2, (1-p)/2 + a*mu**2/2)
    assert v[0] > Q(78,100) and u[1] < Q(45,100)
    assert eta*2*ell*Q(1,32)/eta**2 == low
    assert eta*2*ell*Q(1,4) == high
    print('empty probability in (0.13533528, 0.13533529)')
    print('active probability in (0.86466471, 0.86466472)')
    print('weak upper constant < 0.45, stronger witness fraction > 0.78')
    # Optional explicit persistence certificate for r = 1/2.
    H, delta, T, eps = 31, Q(1,4), 4, Q(1,32)
    M = 144
    power = (1+2*H)/high
    assert power == 504
    speed = eta*M*(1-Q(1,2**int(power)))/(1+2*H)-high
    assert speed > 1
    bracket = (1-negexp((1+delta)*T)[1])/(1+delta)-Q(1,1+H)-eps
    assert eta*ell*bracket > high
    assert delta/2*negexp(high*T)[0] > Q(1,16)
    # Without the two-group normalization factor 2 this certificate must fail.
    assert eta*ell/2*bracket < high
    print('at r=1/2 and M>=144: strict persistence floor > 1/16 for clean columns with occupied input')
    print('PASS')

if __name__ == '__main__':
    assert __debug__
    audit()
