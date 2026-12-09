"""Exact rational enclosure for the square-layer coercivity coefficient."""
from collections import Counter
from fractions import Fraction as Q
from math import isqrt

SCALE = 10**25
M = 10


def down(v):
    return Q((v*SCALE).__floor__(), SCALE)


def up(v):
    return Q((v*SCALE).__ceil__(), SCALE)


def root_square(n):
    a = isqrt(n*SCALE*SCALE)
    return Q(a,SCALE), Q(a + int(a*a != n*SCALE*SCALE), SCALE)


def atan_inverse(q):
    partial = sum((-1)**j * Q(1,(2*j+1)*q**(2*j+1)) for j in range(22))
    return partial, partial + Q(1,45*q**45)


def neg_exp(x):
    # The alternating terms decrease on [0,1]. Six squarings retrieve exp(-x).
    u = x/64
    assert 0 <= u <= 1
    term, total = Q(1), Q(1)
    for i in range(1,24):
        term *= -u/i
        total += term
    left, right = down(total), up(total - term*u/24)
    for _ in range(6):
        left, right = down(left*left), up(right*right)
    return left, right


def upper_B(q):
    return q*(1+q)/(1-q)**3


def enclose(t):
    a1,a2 = atan_inverse(5)
    b1,b2 = atan_inverse(239)
    lo,hi = down(16*a1-4*b2), up(16*a2-4*b1)
    def radial(n):
        r1,r2 = root_square(n)
        return neg_exp(2*hi*t*r2)[0], neg_exp(2*lo*t*r1)[1]
    qlo,qhi = radial(1)
    h = Counter(x*x+y*y for x in range(-M,M+1) for y in range(-M,M+1)
                if (x or y) and (x+y)%2 == 0)
    penalty = Q(0)
    for n, multiplicity in h.items():
        radius = root_square(n)[1]
        penalty += up(Q(multiplicity,2)*radius*upper_B(radial(n)[1])/qlo)
    ratio = qhi*Q((M+2)**2,(M+1)**2)
    assert ratio<1
    tail = up(6*(1+qhi)/(1-qhi)**3*(M+1)**2*qhi**M/(1-ratio))
    lower = down(2*(1-qhi)/(1+qhi)**3-penalty-tail)
    return lower, qlo, tail


if __name__ == "__main__":
    for t, required in [(Q(5,12),Q(1,25)), (Q(1,2),Q(2,3))]:
        lower,qlo,tail = enclose(t)
        assert lower > required
        print(f"t={t}, K/q >= {lower}, omitted normalized penalty <= {tail}")
        print(f"certified K/q > {required}; q >= {qlo}")
