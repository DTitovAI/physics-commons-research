"""Generate the six-spin positive-control certificate from the Hamiltonian."""
import argparse
from fractions import Fraction
from itertools import product
import json
from math import lcm
from pathlib import Path


def endpoints(x, y, z):
    if (x + z) % 2 == 0:
        return ((x, y, z), (x + 1, y + 1, z))
    return ((x + 1, y, z), (x, y + 1, z))


def certificate(g, h):
    denominator = 4 * lcm(g.denominator, h.denominator)
    terms = []
    for z, x in product(range(2), repeat=2):
        y = x
        center = endpoints(x, y, z)
        apex = sorted({(x + dx, y + dy, z) for dx, dy in product(range(2), repeat=2)} - set(center))
        upper = endpoints(x, y, z + 1)
        rows = [[3 * denominator // 4, []]]
        groups = [(Fraction(1), [center]), (g, product(center, apex)), (h, product(center, upper))]
        for coupling, bonds in groups:
            coefficient = coupling * denominator / 4
            assert coefficient.denominator == 1
            if coefficient:
                for bond in bonds:
                    for axis in 'XYZ':
                        rows.append([int(coefficient), [[*site, axis] for site in sorted(bond)]])
        terms.append({'weight': 1, 'matrix': rows})
    return {'claim': 'ground_state', 'g': g.as_integer_ratio(), 'h': h.as_integer_ratio(),
            'denominator': denominator, 'terms': terms}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--g', type=Fraction, default=Fraction(12, 25))
    args = parser.parse_args()
    args.output.write_text(json.dumps(certificate(args.g, Fraction(9, 100)), separators=(',', ':')) + '\n')
