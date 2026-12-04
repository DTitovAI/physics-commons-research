"""Exact translation periods from the two lines of the reduced cubic-code variety.

Run `python orders.py OUTPUT_DIRECTORY` with SymPy installed.
"""

import argparse
from functools import lru_cache
from itertools import count
import json
from math import gcd, lcm
from pathlib import Path

from sympy import factorint


def remainder(a, modulus):
    while a.bit_length() >= modulus.bit_length():
        a ^= modulus << (a.bit_length() - modulus.bit_length())
    return a


def carryless_product(a, b):
    value = 0
    while b:
        bit = b & -b
        value ^= a << (bit.bit_length() - 1)
        b ^= bit
    return value


def coefficient_modulus(m):
    mod = 1 | (1 << m)
    if m % 3 == 0:
        quotient = 0
        while mod.bit_length() >= 3:
            pos = mod.bit_length() - 3
            quotient ^= 1 << pos
            mod ^= 7 << pos
        assert mod == 0
        return quotient
    return mod


class Line:
    """F4[z] on the surviving odd-order roots, with omega^2 = 1 + omega."""

    def __init__(self, m):
        self.modulus = coefficient_modulus(m)

    def multiply(self, left, right):
        a, b = left
        c, d = right
        ac = carryless_product(a, c)
        bd = carryless_product(b, d)
        cross = carryless_product(a ^ b, c ^ d)
        return (remainder(ac ^ bd, self.modulus),
                remainder(cross ^ ac, self.modulus))

    def power(self, element, exponent):
        result = (1, 0)
        while exponent:
            if exponent & 1:
                result = self.multiply(result, element)
            element = self.multiply(element, element)
            exponent >>= 1
        return result

    def order(self, element, multiple):
        assert self.power(element, multiple) == (1, 0)
        order = multiple
        for p, exponent in factors(multiple):
            for _ in range(exponent):
                if self.power(element, order // p) != (1, 0):
                    break
                order //= p
        return order


@lru_cache(maxsize=None)
def factors(n):
    return tuple(sorted((int(p), int(e)) for p, e in factorint(n).items()))


def splitting_degree(m):
    if m == 1:
        return 2
    k, residue = 1, 2 % m
    while residue != 1:
        residue = 2 * residue % m
        k += 1
    return lcm(k, 2)


@lru_cache(maxsize=None)
def odd_orders(m):
    ring = Line(m)
    exponent = (1 << splitting_degree(m)) - 1
    x = (1, remainder(3, ring.modulus))
    y = (remainder(2, ring.modulus), remainder(3, ring.modulus))
    product = ring.multiply(x, y)
    ratio = ring.multiply(x, ring.power(y, exponent - 1))
    diagonal = ring.order(product, exponent)
    antidiagonal = ring.order(ratio, exponent)
    axis = ring.order(x, exponent)
    assert axis == lcm(diagonal, antidiagonal)
    return diagonal, antidiagonal, axis


def lucas_certificates(primes):
    rows = {}

    def certify(p):
        if p == 2 or p in rows:
            return
        fac = factors(p - 1)
        for q, _ in fac:
            certify(q)
        for w in count(2):
            if pow(w, p-1, p) == 1 and all(
                gcd(pow(w, (p-1)//q, p) - 1, p) == 1 for q, _ in fac
            ):
                rows[p] = [p, w, fac]
                return

    for prime in primes:
        certify(prime)
    return [rows[p] for p in sorted(rows)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--through', type=int, default=128)
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    orders, mixed = [], []
    primes = set()
    for radius in range(1, args.through + 1):
        s = radius & -radius
        m = radius // s
        diagonal, antidiagonal, axis = odd_orders(m)
        fac = factors(2 * s * axis)
        orders.append(fac)
        primes.update(p for p, _ in fac)
        mixed.append([radius, s, diagonal, antidiagonal, 2 * s * axis])
    data = {'orders': orders, 'prime_certificates': lucas_certificates(primes)}
    (args.directory / 'submission').mkdir(exist_ok=True)
    (args.directory / 'submission' / 'orders.json').write_text(
        json.dumps(data, separators=(',', ':')) + '\n')
    (args.directory / 'mixed_orders.json').write_text(json.dumps(mixed) + '\n')
    print(f'{len(mixed)} radii, {len(data["prime_certificates"])} prime certificates; '
          f'largest axis order {max(row[-1] for row in mixed)}')


if __name__ == '__main__':
    main()
