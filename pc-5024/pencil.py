"""Exact Gram certificates for a binary, lossy Maxwell slab."""

from fractions import Fraction
from functools import lru_cache
from math import gcd, lcm

from sympy.polys.domains import QQ, QQ_I
from sympy.polys.matrices import DomainMatrix


def gaussian(real=0, imag=0):
    a, b = Fraction(real), Fraction(imag)
    return QQ_I.dtype(QQ(a.numerator, a.denominator), QQ(b.numerator, b.denominator))


def conjugate(z):
    return QQ_I.dtype(z.x, -z.y)


def power(z):
    value = z.x * z.x + z.y * z.y
    return Fraction(int(value.numerator), int(value.denominator))


def matrix(rows):
    return DomainMatrix(rows, (len(rows), len(rows[0])), QQ_I)


@lru_cache(None)
def background(cells):
    phase = gaussian(Fraction(63, 65), Fraction(16, 65))
    scale = gaussian(Fraction(4, 65))
    operator = [[gaussian() for _ in range(cells)] for _ in range(cells)]
    for j in range(cells):
        diagonal = gaussian(2) - scale * gaussian(1, Fraction(1, 20))
        if j in (0, cells - 1):
            diagonal -= phase
        operator[j][j] = diagonal / scale
        if j:
            operator[j][j - 1] = operator[j - 1][j] = -gaussian(1) / scale
    green = matrix(operator).inv()
    source = (conjugate(phase) - phase) / scale
    return green, [row[0] * source for row in green.to_list()]


class Pencil:
    def __init__(self, seed):
        denominator = seed["denominator"]
        rows = [[gaussian(Fraction(a, denominator), Fraction(b, denominator))
                 for a, b in row] for row in seed["factor"]]
        polarization = matrix(rows)
        green, self.incident = background(len(rows))
        self.fields = (green * polarization).to_list()
        rhs = []
        for p, field, incident in zip(rows, self.fields, self.incident):
            variance = sum(power(z) for z in p)
            mixed = sum((x * conjugate(y) for x, y in zip(p, field)), gaussian())
            rhs.append([gaussian(variance) / conjugate(incident), -mixed / conjugate(incident)])
        solution = (polarization.inv() * matrix(rhs)).to_list()
        self.drives = [(conjugate(a), conjugate(b)) for a, b in solution]

    def endpoint(self, b):
        contrast = gaussian(b - 1)
        drive = [slope / contrast + offset for slope, offset in self.drives]
        columns = [[field[k] + incident * amplitude
                    for field, incident in zip(self.fields, self.incident)] + [amplitude]
                   for k, amplitude in enumerate(drive)]
        lower = sum(power(x[0] - x[-1]) for x in columns) / sum(power(z) for z in drive)
        return columns, lower

    def certificate(self, left, right):
        endpoints = []
        bounds = []
        common_scale = 1
        for b in (left, right):
            columns, lower = self.endpoint(b)
            bounds.append(lower)
            terms = []
            for column in columns:
                d = lcm(*(int(component.denominator) for z in column for component in (z.x, z.y)))
                vector = [[int(d * z.x), int(d * z.y)] for z in column]
                factor = gcd(*(abs(value) for pair in vector for value in pair))
                vector = [[a // factor, c // factor] for a, c in vector]
                weight = (b - 1) * Fraction(factor * factor, d * d)
                common_scale = lcm(common_scale, weight.denominator)
                terms.append((weight, vector))
            endpoints.append(terms)
        integer_terms = [[{"weight": int(weight * common_scale), "vector": vector}
                          for weight, vector in terms] for terms in endpoints]
        divisor = gcd(*(term["weight"] for terms in integer_terms for term in terms))
        for terms in integer_terms:
            for term in terms:
                term["weight"] //= divisor
        return {"cells": len(self.incident),
                "permittivity_interval": [[b.numerator, b.denominator] for b in (left, right)],
                "bernstein": integer_terms}, min(bounds)


def exact_physical_maximum(cells, permittivity):
    """Enumerate binary designs by direct field solves in polarization coordinates."""
    green, incident = background(cells)
    green = green.to_list()
    source = matrix([[z] for z in incident])
    contrast = gaussian(permittivity - 1)
    values = []
    for mask in range(1 << cells):
        operator = [[gaussian(int(i == j)) - (contrast * green[i][j] if mask & (1 << j) else gaussian())
                     for j in range(cells)] for i in range(cells)]
        field = (matrix(operator).inv() * source).to_list()
        values.append(power(field[0][0] - gaussian(1)))
    maximum = max(values)
    return maximum, [mask for mask, value in enumerate(values) if value == maximum]
