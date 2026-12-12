"""Rational outward enclosures for both conditional minimizers. Python standard library."""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt

SCALE = 10**45


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    def __add__(self, other):
        other = interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return interval(other) + (-self)

    def __mul__(self, other):
        other = interval(other)
        products = [a*b for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        return Interval(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = interval(other)
        assert other.lo * other.hi > 0
        return self * Interval(1/other.hi, 1/other.lo)

    def __rtruediv__(self, other):
        return interval(other)/self


def interval(x):
    return x if isinstance(x,Interval) else Interval(Q(x),Q(x))


def compact(x):
    """Outward rounding to a fixed denominator, useful for long matrix calculations."""
    x = interval(x)
    return Interval(Q(x.lo*SCALE//1,SCALE),Q(-(-x.hi*SCALE//1),SCALE))


def root(x):
    x = interval(x)
    assert x.lo >= 0
    low = isqrt(x.lo.numerator * SCALE**2 // x.lo.denominator)
    high = isqrt(x.hi.numerator * SCALE**2 // x.hi.denominator) + 1
    return Interval(Q(low,SCALE),Q(high,SCALE))


def term(multiplicity, denominator, derivative):
    d = root(denominator)
    value = multiplicity / d
    return value, -value * derivative / (2*denominator)


def nine(v):
    s = root(3)
    terms = [(s+2*s/v, -2*s/(v*v)),
             term(3, 4-4*v*v, -8*v), term(6, 4-v*v, -2*v),
             term(12,2-v,-1), term(6,2+2*v,2)]
    return tuple(map(sum,zip(*terms)))


def ten(v):
    s = root(2)
    h = root(1+v)
    twice_square = 2*(1+2*s)
    terms = [(interval(Q(1,2))+twice_square/v, -twice_square/(v*v)),
             (8*h/v, -4*(2+v)/(v*v*h))]
    for c in (2+s,2-s):
        terms.append(term(8,4-c*v*v,-2*c*v))
    return tuple(map(sum,zip(*terms)))


def show(x, digits=14):
    k = 10**digits
    def fmt(j):
        return f'{j//k}.{j%k:0{digits}d}'
    assert x.lo > 0
    return f'[{fmt(x.lo*k//1)}, {fmt(-(-x.hi*k//1))}]'


def critical_radius(energy):
    lo,hi = Q(1,4),Q(99,100)
    assert energy(interval(lo))[1].hi < 0 < energy(interval(hi))[1].lo
    for _ in range(72):
        mid = (lo+hi)/2
        deriv = energy(interval(mid))[1]
        if deriv.hi < 0:
            lo = mid
        elif deriv.lo > 0:
            hi = mid
        else:
            raise ArithmeticError('Increase square-root precision')
    assert energy(interval(lo))[1].hi < 0 < energy(interval(hi))[1].lo
    return Interval(lo,hi)


def verify():
    for number, energy, expected in [(9,nine,('25.759986530','25.759986532')),
                                      (10,ten,('32.716949459','32.716949461'))]:
        v = critical_radius(energy)
        height = root(1-v*v)
        e = energy(v)[0]
        assert Q(expected[0]) < e.lo <= e.hi < Q(expected[1])
        print(f'N={number} ring radius {show(v)}, height {show(height)}, energy {show(e)}')
    assert Q(27,2)+Q(567,44) > 26
    print('All-equatorial lower bound for nine points exceeds 26.')


if __name__ == '__main__':
    verify()
