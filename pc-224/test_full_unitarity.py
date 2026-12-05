"""Check the sign of the isotensor S wave at s=5 for the submitted amplitudes.

All coefficients, energies and angular endpoints are exact rationals. Each
angular cell contributes an interval enclosing its entire integrand. Uses
python-flint only, independently of the finite-window checker.
"""
from fractions import Fraction
import json
from pathlib import Path

from flint import acb, arb, ctx


def coefficient(raw):
    value = Fraction(raw)
    return arb(value.numerator) / value.denominator


def amplitude(terms, a, b, c):
    total = acb(0)
    for i, j, k, weight in terms:
        pair = b**j * c**k
        if j != k:
            pair += b**k * c**j
        total += weight * a**i * pair
    return total


def imaginary_s_wave(terms, cells=512):
    scale = (arb(8) / 3).sqrt()
    iunit = acb(0, 1)
    s = (scale + iunit) / (scale - iunit)  # upper rim at s=5
    def below_cut(x):
        root = (4 - x).sqrt()
        return (scale - root) / (scale + root)

    integral = arb(0)
    for j in range(cells):
        x = arb(-1) + (arb(2 * j + 1, 1) / cells)
        t, u = below_cut((x - 1) / 2), below_cut(-(1 + x) / 2)
        isotensor = amplitude(terms, t, s, u) + amplitude(terms, u, t, s)
        integral += isotensor.imag / cells
    return integral


def main():
    ctx.prec = 160
    root = Path(__file__).resolve().parent
    models = {'decimal': root / 'submission' / 'amplitude.json'}
    models.update({name: root / 'family' / name / 'rational.json'
                   for name in ('0', '1', '2', '3', 'center')})
    for name, path in models.items():
        data = json.loads(path.read_text(), parse_float=str)
        if isinstance(data, dict):
            data = data['terms']
        terms = [(i, j, k, coefficient(value)) for i, j, k, value in data]
        result = imaginary_s_wave(terms)
        if not result < -arb(7) / 100:
            raise ArithmeticError(f'Strict upper bound failed for {name}: {result}')
        print(name, result)


if __name__ == '__main__':
    main()
