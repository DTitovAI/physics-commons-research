"""Exact consistency tests for Section 5 and the sharp exterior constant.
Python 3, standard library only. Polynomials in t=tanh(x), ascending order.
This exercise does not check the infinite-dimensional compactness argument.
"""
from fractions import Fraction as Q
from math import factorial as fact
from functools import reduce
from itertools import combinations
import operator


class P(tuple):
    def __new__(cls, a):
        v = list(map(Q, a if isinstance(a, (list, tuple)) else [a]))
        while len(v) > 1 and v[-1] == 0:
            v.pop()
        return super().__new__(cls, v or [Q(0)])

    def __add__(self, other):
        p = P(other)
        v = list(self) + [Q(0)] * max(0, len(p) - len(self))
        for i, c in enumerate(p):
            v[i] += c
        return P(v)

    __radd__ = __add__

    def __neg__(self):
        return P([-c for c in self])

    def __sub__(self, other):
        return self + (-P(other))

    def __rsub__(self, other):
        return P(other) + (-self)

    def __mul__(self, other):
        p = P(other)
        a = [Q(0)] * (len(self) + len(p) - 1)
        for i, u in enumerate(self):
            for j, v in enumerate(p):
                a[i + j] += u * v
        return P(a)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n >= 0
        return reduce(operator.mul, [self] * n, P(1))

    def diff(self, n=1):
        p = self
        for _ in range(n):
            p = P([k * p[k] for k in range(1, len(p))])
        return p

    def integral(self):
        return sum(2 * self[i] / (i + 1) for i in range(0, len(self), 2))


t = P([0, 1])
s = 1 - t*t


def D(p, m=0):
    # d_x [s^(m/2) p] = s^(m/2) D(p,m)
    return s*p.diff() - m*t*p


def check(n):
    # Generate Rodrigues polynomials directly, then verify the ODE.
    leg = ((-s)**n).diff(n) * Q(1, (2**n)*fact(n))
    v = 1 - n*(n+1)*s
    orbitals = {}
    w = K = E = P(0)
    for m in range(1, n+1):
        p = leg.diff(m)
        e = 1 - m*m
        a = (s**(m-1)*p*p).integral()
        assert a > 0
        assert D(D(p,m),m) == (v-e)*p
        assert sum(p) != 0 and sum(c*(-1)**i for i,c in enumerate(p)) != 0
        orbitals[m] = p
        y2 = s**m * p*p * (1/a)
        w += y2
        K += s**m * D(p,m)**2 * (1/a)
        E += e*y2
    assert D(D(w))*Q(1,2) - K + E == v*w
    assert w.diff()[0] == 0 and sum(w) == 0 and sum(w.diff()) < 0
    for (i, p), (j, q) in combinations(orbitals.items(), 2):
        W = D(p,i)*q - p*D(q,j)
        assert D(W, i+j) == (i*i-j*j)*p*q
        if (i+j) % 2 == 0:
            assert (s**((i+j)//2-1)*p*q).integral() == 0
        else:
            assert all(a == 0 for a in (p*q)[::2])
    # s has a simple zero at t=1. w/s tends to -w'(1)/2 > 0.
    # Hence the right tail integral int_t^1 (w/s) dt divided by w tends to 1/2.
    if n == 2:
        assert w == Q(3,4)*(1-t**4)
    print(f"N={n:2d}  orbitals={n:2d}  pairs={n*(n-1)//2:2d}  "
          f"reconstruction=exact  lim(w/s)={-sum(w.diff())/2}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for n in range(1, 11):
        check(n)
