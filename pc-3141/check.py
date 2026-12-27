"""Exact finite tests for Sections 2, 3 and 6. Run with python3 -I -B check.py."""
from fractions import Fraction as F
from itertools import product
from math import comb

assert __debug__


def f(u):
    a, b = u
    return a*a-b, a*b


def coords(r, t):
    return r+t, r*t


def step(l, r):
    return tuple(v+x-y for v, x, y in zip(r, f(l), f(r)))


def along(which, x):
    return coords(x, F(1, 3)) if which == 0 else coords(F(1, 12), x)


def projection(which, x, y):
    # The vector (1, fixed) is constant on each line.
    fixed = [F(1, 3), F(1, 12)][which]
    speed = x+y+fixed
    a, b = along(which, x), along(which, y)
    assert 0 < speed < 1
    assert (b[0]-a[0], b[1]-a[1]) == (y-x, fixed*(y-x))
    assert tuple(v-u for u, v in zip(f(a), f(b))) == (speed*(y-x), fixed*speed*(y-x))
    return y-x, speed*(y-x)


def line_tests():
    n = flips = 0
    for k, center in enumerate([F(1, 12), F(1, 3)]):
        samples = [center+F(z, 120) for z in range(-3, 4)]
        for l, r, b in product(samples, repeat=3):
            q, flux = projection(k, l, r)
            p, right = projection(k, r, b)
            _, left = projection(k, l, b)
            assert step(along(k, l), along(k, r)) == along(k, r-flux)
            # the new spatial wave and the one-sided comparison
            assert projection(k, r-flux, b-right)[0] == p-right+flux
            new = projection(k, r-flux, b)[0]
            assert new == p-right+left
            assert abs(new) <= abs(p-right)+abs(left)
            flips += new*p < 0
            n += 1
    assert flips > 0
    print("Pure triples in the coupled flux", n, "sign reversals", flips)


def drift_tests():
    rho = F(15, 16)
    g = F(3, 20)
    def d(z):
        return (1-rho)/(1+rho)*rho**abs(z)
    def P(z):
        return rho**z/(1+rho) if z >= 0 else 1-rho**(1-z)/(1+rho)
    count = 0
    for a, b in product([F(7, 10), F(4, 5)], [F(9, 20), F(11, 20)]):
        for z in range(-48, 49):
            assert P(z)-P(z+1) == d(z)
            for sign in (1, -1):
                pa, pb = (a, b) if sign == 1 else (b, a)
                avg = sum((pa if x else 1-pa)*(pb if y else 1-pb)*P(sign*(z+x-y))
                          for x, y in product((0, 1), repeat=2))
                assert avg-P(sign*z) <= -g*d(z)/2
                count += 1
    print("Geometric drift at endpoint speeds, both orders", count)


def product_tests():
    # Compute drift of the kernel-weighted displacement directly.
    # No covariance expansion here. R is the ratio after a right shift.
    rho = F(15, 16)
    g = F(3, 20)
    def cost(a, b, R, ratio, fast):
        if fast:
            return -a*(1-b)*R + (1-a)*b*ratio
        return -(1-a)*b + a*(1-b)*R*ratio
    n = 0
    for fast, x, y, R, ratio in product(
            (True, False), (F(7, 10), F(4, 5)), (F(9, 20), F(11, 20)),
            (F(99, 100), F(101, 100)), (rho, 1/rho)):
        a, b = (x, y) if fast else (y, x)
        assert cost(a, b, R, ratio, fast) <= -g/4
        n += 1
    a, b = F(2, 5), F(3, 5)
    assert cost(a, b, 1, rho, False) == F(-21, 100)
    assert cost(a, b, 4, rho, False) == F(6, 25)
    print("Weighted drift corners", n, "large-shift control", F(6, 25))


def clock_tests():
    count = 0
    for h, s in [(F(1), F(1)), (F(2, 3), F(1, 19)), (F(1, 97), F(5, 7))]:
        p, delta = s/(s+h), s*h/(s+h)
        assert h*p == s*(1-p) == delta
        def budget(t):
            return F(1, (t+1)*(t+2))
        cost_u = cost_z = F(0)
        for n in range(26):
            mass = [comb(n, j)*p**j*(1-p)**(n-j) for j in range(n+1)]
            assert sum(mass) == 1
            assert sum(x*(h*j-n*delta)**2 for j, x in enumerate(mass)) == n*h*h*p*(1-p)
            assert sum(x*(s*(n-j)-n*delta)**2 for j, x in enumerate(mass)) == n*s*s*p*(1-p)
            assert cost_u == h*sum(x*F(j, j+1) for j, x in enumerate(mass))
            assert cost_z == s*sum(x*F(n-j, n-j+1) for j, x in enumerate(mass))
            cost_u += delta*sum(x*budget(j) for j, x in enumerate(mass))
            cost_z += delta*sum(x*budget(n-j) for j, x in enumerate(mass))
            count += 1
    print("Exact auxiliary clock distributions and charging identities", count)


if __name__ == "__main__":
    line_tests()
    drift_tests()
    product_tests()
    clock_tests()
