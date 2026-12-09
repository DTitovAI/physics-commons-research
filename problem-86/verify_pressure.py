"""Exact certificate for a pressure-dependent Einstein–Vlasov comparison function.

Run with Python 3.9 or newer. All signs, including the endpoints, are checked by
integer arithmetic on dyadic rectangles. The search program is not needed.
"""
from fractions import Fraction
from math import comb, lcm
from pathlib import Path
import json
import sys


class Poly:
    """Bivariate power-basis polynomial in t=(u-1)/2 and w=3p/rho."""
    def __init__(self, coefficients):
        if not isinstance(coefficients, dict):
            coefficients = {(0, 0): coefficients}
        self.coef = {k: v for k, v in coefficients.items() if v}

    @staticmethod
    def convert(other):
        return other if isinstance(other, Poly) else Poly(other)

    def __add__(self, other):
        coefficients = self.coef.copy()
        for k, v in self.convert(other).coef.items():
            coefficients[k] = coefficients.get(k, 0) + v
        return Poly(coefficients)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.coef.items()})

    def __sub__(self, other):
        return self + (-self.convert(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        coefficients = {}
        for (i, j), x in self.coef.items():
            for (k, l), y in self.convert(other).coef.items():
                key = (i+k, j+l)
                coefficients[key] = coefficients.get(key, 0) + x*y
        return Poly(coefficients)

    __rmul__ = __mul__

    def derivative(self, axis):
        coefficients = {}
        for (i, j), c in self.coef.items():
            if axis == 0 and i:
                coefficients[i-1, j] = i*c
            if axis == 1 and j:
                coefficients[i, j-1] = j*c
        return Poly(coefficients)

    def at(self, t, w):
        return sum(v*t**i*w**j for (i, j), v in self.coef.items())


def horner(coefficients, z):
    p = Poly(0)
    for c in reversed(coefficients):
        p = z*p + c
    return p


def chebyshev(z, count):
    sequence = [Poly(1), z]
    while len(sequence) < count:
        sequence.append(2*z*sequence[-1] - sequence[-2])
    return sequence[:count]


def certificate_polynomials(data):
    t = Poly({(1, 0): 1})
    w = Poly({(0, 1): 1})
    u = 1+2*t
    v = u-2
    unit = Fraction(1, data['denominator'])
    p = horner([34116313,15807924,-30708411,-18336774,-877885], v)
    d = horner([100000000,119686210,21653142,-8209590], v)
    coeff = data['chebyshev']
    cu = chebyshev(v, len(coeff))
    cw = chebyshev(2*w-1, len(coeff[0]))
    cross = sum(a*cu[i]*cw[j] for i, row in enumerate(coeff) for j, a in enumerate(row))
    shift = data['center_pad'] + Fraction(data['endpoint_shift'], 2)*(3-u)
    n = p + unit*shift*d + (10**8*unit)*(u-1)*(3-u)*cross
    j = Fraction(1, 2)*(n.derivative(0)*d-n*d.derivative(0))
    k = n.derivative(1)*d
    rem = d-n
    vfactor = 3+u*w
    velocity_u = u*(6*w*rem*(3-u)-(3*w+1)*n*vfactor)
    velocity_w = 2*w*(w-1)*n*vfactor
    inward = j*velocity_u + k*velocity_w - 6*w*n*rem*(u-1)*d
    peak = Fraction(n.at(0, 0), d.at(0, 0))
    if any(i == 0 and j > 0 for i, j in n.coef):
        raise ValueError('The peak must be independent of pressure at u=1')
    checks = {'denominator': d, 'positive numerator': n, 'barrier below one': rem,
              'decreasing in u': -j, 'excess moment sign': w*k-u*j,
              'inward at zero excess': inward}
    return peak, checks


def bernstein_matrix(p):
    """Tensor Bernstein coefficients on the unit square, with a positive common scale."""
    m = max(i for i, j in p.coef)
    n = max(j for i, j in p.coef)
    coefficients = [[Fraction(0) for _ in range(n+1)] for _ in range(m+1)]
    for (k, l), a in p.coef.items():
        a = Fraction(a, comb(m, k)*comb(n, l))
        for i in range(k, m+1):
            f = a*comb(i, k)
            for j in range(l, n+1):
                coefficients[i][j] += f*comb(j, l)
    common = lcm(*(x.denominator for row in coefficients for x in row))
    return [[int(common*x) for x in row] for row in coefficients]


def split_line(values):
    """De Casteljau at 1/2. Use a common positive power of two instead of dividing."""
    left, right = [], []
    values = list(values)
    while values:
        exponent = len(values)-1
        left.append(values[0] << exponent)
        right.append(values[-1] << exponent)
        values = [a+b for a, b in zip(values, values[1:])]
    return left, right[::-1]


def halves(net, axis):
    if axis == 0:
        net = list(zip(*net))
    first, second = zip(*(split_line(line) for line in net))
    if axis == 0:
        return list(zip(*first)), list(zip(*second))
    return first, second


def assert_positive(p, label):
    net = bernstein_matrix(p)
    stack = [(net, 0, 0, 0, 0)]
    leaves = max_depth = 0
    while stack:
        net, it, iw, dt, dw = stack.pop()
        depth = dt+dw
        if all(min(row) > 0 for row in net):
            leaves += 1
            max_depth = max(depth, max_depth)
            continue
        corners = (net[0][0], net[0][-1], net[-1][0], net[-1][-1])
        if min(corners) <= 0 or depth >= 48:
            raise ValueError(f'{label}: check failed at box t={it}/2^{dt}, w={iw}/2^{dw}')
        axis = 0 if dt <= dw or len(net[0]) == 1 else 1
        a, b = halves(net, axis)
        if axis == 0:
            stack.extend([(a, 2*it, iw, dt+1, dw), (b, 2*it+1, iw, dt+1, dw)])
        else:
            stack.extend([(a, it, 2*iw, dt, dw+1), (b, it, 2*iw+1, dt, dw+1)])
    print(f'{label}: strictly positive on the closed square ({leaves} rectangles, depth {max_depth})')


def main():
    path = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).with_name('pressure.json')
    peak, tests = certificate_polynomials(json.loads(path.read_text()))
    if not Fraction(3, 7) < peak < Fraction(1, 2):
        raise ValueError('invalid endpoint for the first-contact proof')
    for label, polynomial in tests.items():
        assert_positive(polynomial, label)
    print(f'F(1,w) = {peak} = {float(peak):.12f} (display rounded)')


if __name__ == '__main__':
    main()
