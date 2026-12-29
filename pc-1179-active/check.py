"""Rational enclosures for Section 7. Python 3 with assertions enabled."""
from fractions import Fraction as F
from math import factorial

assert __debug__


class I:
    def __init__(self, lo, hi=None):
        self.l = F(lo)
        self.h = F(hi) if hi is not None else self.l
        assert self.l <= self.h

    def __add__(self, rhs):
        v = interval(rhs)
        return I(self.l+v.l, self.h+v.h)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.h, -self.l)

    def __sub__(self, rhs):
        return self + (-interval(rhs))

    def __rsub__(self, lhs):
        return interval(lhs) - self

    def __mul__(self, rhs):
        v = interval(rhs)
        p = [a*b for a in (self.l, self.h) for b in (v.l, v.h)]
        return I(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(self, rhs):
        v = interval(rhs)
        assert v.l > 0
        return self * I(1/v.h, 1/v.l)

    def display(self):
        n = 10**9
        return '[%d,%d] e-9' % (self.l*n//1, -((-self.h*n)//1))


def interval(x):
    return x if isinstance(x,I) else I(x)


def expminus(x):
    # Taylor at 0 through odd/even order. The sign of the
    # Lagrange remainder is known for every nonnegative input.
    x = interval(x)
    assert 0 <= x.l <= x.h <= 3

    def poly(t, k):
        return sum((-t)**i / factorial(i) for i in range(k+1))

    a, z = poly(x.h, 25), poly(x.l, 26)
    # Round out before the next evaluation to limit integer size.
    n = 10**15
    return I(F(a*n//1, n), F(-((-z*n)//1), n))


b = 2*expminus(F(1,100))
rho = expminus(2-b)
tau = 1-rho
p = 1-expminus(b)
assert b.l > F('1.98') and b.h < 2
assert tau.h < F('0.02') and p.h < F('0.87')


def h(s):
    return 1-expminus(b*min(1, max(0, 8*s-1)))


def L(s):
    w = min(F(1,8), max(0, s-F(1,8)))
    return w-h(s)/(8*b)+p*max(0, s-F(1,4))


rows = [('0.085',0,'1.385','0.128'),
        ('0.085',1,'1.407','0.1322'),
        ('0.090',0,'1.373','0.1362'),
        ('0.090',1,'1.395','0.140')]
for rr, up, xx, yy in rows:
    r, x, y = map(F,(rr, xx, yy))
    z = [rho*L(s)+up*tau*s for s in (x,y)]
    f, g = 2+z[0], z[1]
    dx = ((1-r)*f+r*g)/2-x
    dy = (r*f+(1-r)*g)/2-y
    nu = rho*(h(x)+h(y))/2+tau*up
    if up:
        assert dx.h < 0 and dy.h < 0
    else:
        assert dx.l > 0 and dy.l > 0
    if rr == '0.085' and up:
        assert nu.h < F('0.496')
    if rr == '0.090' and not up:
        assert nu.l > F('0.502')
    print(rr, 'upper' if up else 'lower',
          'dx', dx.display(), 'dy', dy.display(), 'N', nu.display())

assert F('1.188')**2 > F('1.41') and F('.376')**2 > F('.141')
assert F('1.188')+F('.376') < F('1.57')
assert F('1.17')**2 < F('1.37') and F('.357')**2 < F('.128')
assert F('.02')*(1+F('1.57')/F('1.17')) < F('.05')
assert F('.02')*(1+F('1.57')/F('.357')) < F('.11')
assert F('2.11')/(2-F('.87')-F('.05')) < F('2.1')
assert F('2.1')**2/F('1.37') + 1/F('.128') < F('3.4')**2
low = 4*rho*b*expminus(8*b*(F('.141')-F('.125')))
other = F('.02')*F('1.57')*F('3.4')
upper = 8*(other+F('.01')*(F('3.1')+other))
assert low.l > 5 and upper < F('1.2')
assert 2 > (F('1.5')-1+F('.81')*F(9,8))**2
print('lower slope at upper test endpoint', low.display())
print('error coefficient upper bound',upper)
print('endpoint signs, fractions, crossing inequalities and 0.81 sufficient bound verified')
