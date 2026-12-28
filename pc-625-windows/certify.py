"""Rigorous finite examples, exact rational arithmetic including all rounding."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, comb
from moments import cubic

SCALE = 10**18


def print_dec(x, up=False, digits=10):
    u = 10**digits
    k = -((-x*u)//1) if up else (x*u)//1
    return ('-' if k < 0 else '')+str(abs(k)//u)+'.'+str(abs(k) % u).zfill(digits)


@lru_cache(maxsize=300)
def log_bounds(a):
    assert a >= 1
    z = (a-1)/(a+1)
    assert isinstance(z, F)
    partial = F(0)
    term = 2*z
    for k in range(120):
        partial += term/(2*k+1)
        term *= z*z
    return partial, partial + term/241/(1-z*z)


def sqrt_lo(a):
    return F(isqrt((a*SCALE*SCALE)//1), SCALE)


def moments_at(poly, y):
    return [sum(c*y**i for i, c in enumerate(row)) for row in poly]


def cap(g, t):
    n = len(g)
    q = t**n
    val = (1-q*q+2*sum(g[k]*(t**k-t**(2*n-k)) for k in range(1, n)))/(1-q)**2
    assert val > 0
    return min(F(1), val)


@lru_cache(maxsize=None)
def weight(j, k, c):
    # w=1-t^j, 1/(1+2ct^j+t^(2j)) = sum a_r w^r
    # with a_r=(b_r)/(2+2c), b_r=b_(r-1)-b_(r-2)/(2+2c)
    D = F(2+2*c)
    a_prev, a = F(0), 1/D
    i, l = F(1, k), F(1, 2*j-k)
    out, mass = F(0), F(0)
    for r in range(1, 400):
        out += a*(i-l)
        mass += a
        a_prev, a = a, a-a_prev/D
        i *= F(j*r, k+j*r)
        l *= F(j*r, 2*j-k+j*r)
        assert a > 0 and mass <= 1
        if 1-mass < F(1, 10**17):
            return out, out + (1-mass)*i
    raise ArithmeticError()


def upper_approx(g, c=1):
    # rigorous enclosure of U_j^(c) minus 3K
    j = len(g)
    p, q = log_bounds(F(2+2*c))
    p, q = p/(2*j), q/(2*j)
    for k in range(1, j):
        u, v = weight(j, k, c)
        p += min(-g[k]*u, -g[k]*v)
        q += max(-g[k]*u, -g[k]*v)
    assert 0 <= q-p < F(1, 10**13)
    return p, q


def block(n, g):
    assert 2*n-1 <= len(g)
    vals = [upper_approx(g[:j], 4) for j in range(n, 2*n)]
    return tuple(sum(col)/n for col in zip(*vals))


def field_error(g, t):
    n = len(g)
    x = n*log_bounds(1/t)[0]/2
    return cap(g, t)*(1+log_bounds(1+t**n)[1]/x)/n


def critical_bound(g, Klo, t):
    u = cap(g, t)
    return (Klo+log_bounds(1/t)[0]/(12*u))*sqrt_lo(1-u*u)


def direct(g):
    # Formula (5.20) of Li et al., with 3K removed.
    a, b = log_bounds(F(2))
    for r in range(1, len(g)):
        moment = (comb(2*r, r) + 2*sum(comb(2*r, r-k)*g[k] for k in range(1, r+1)))/F(4**r)
        assert 0 <= moment <= 1
        a -= moment/(2*r)
        b -= moment/(2*r)
    return a, b


def main():
    assert __debug__
    data = cubic()
    n = len(data)
    tests = [F(j, 50) for j in range(27, 50)]
    print('Cubic lattice, exact rational checks, order', n-1)
    print('y  lower_P  upper_P  lower_D2  upper_D2  interval_(direct10-U11)')
    for y in [F(1), F(4, 5), F(3, 5), F(1, 2), F(41, 100), F(1, 3), F(1, 4)]:
        a, b = log_bounds(1/y)
        g = moments_at(data, y)
        assert all(abs(v) <= 1 for v in g)
        p, q = upper_approx(g)
        err = min([F(1, n)] + [field_error(g, t) for t in tests])
        lower = max(3*a/4+p-err, 3*a/4+log_bounds(1+y**3)[0], log_bounds(F(2))[0])
        direct_lo, direct_hi = direct(g)
        if y == F(1, 4):
            assert direct_lo > q+F(1057, 10000) and direct_hi < p+F(1058, 10000)
        if y == F(4, 5):
            assert direct_hi < p-F(39, 10000)
        if y == 1:
            # All mass at pi, odd j makes the c=1 residual zero exactly.
            assert direct_hi >= p and direct_lo <= q
            assert direct_hi < upper_approx(g[:-1])[0]
        upper = 3*b/4+q
        ap, aq = block(2, g)
        bp, bq = block(4, g)
        assert 0 < ap-bq <= aq-bp
        assert lower <= upper
        assert lower <= 3*b/4+bq and upper >= 3*a/4+ap-10*(aq-bp)
        if y == 1:
            assert lower <= log_bounds(F(2))[0] <= log_bounds(F(2))[1] <= upper
        print(y, print_dec(lower), print_dec(upper, True), print_dec(ap-bq), print_dec(aq-bp, True), print_dec(direct_lo-q), print_dec(direct_hi-p, True))
    # Scan rational sample points. The certificate needs only the maximizing sample.
    best = (F(0), F(0), F(0))
    for r in range(35, 91):
        y = F(r, 100)
        k = log_bounds(1/y)[0]/4
        g = moments_at(data, y)
        for t in tests:
            best = max(best, (critical_bound(g, k, t), y, t))
    val, y, t = best
    print('Kc >=', print_dec(val), 'at y =', y, 't =', t, 'using (14)')
    assert val > F(1, 6)
    print('all exact interval checks passed')


if __name__ == "__main__":
    main()
