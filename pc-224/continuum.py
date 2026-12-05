"""Standalone real-ball verification of the finite-energy pion rectangle.

Only the five rational models in family/ are input. See reproduction.md for
normalizations, a uniform quadrature error proof and the precise assertions.
"""
import argparse
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

from flint import acb, arb, ctx
from sympy import QQ, sqrt


TARGETS = {'center': ('.00175', '.00017'), '0': ('.00145', '.00011'),
           '1': ('.00145', '.00023'), '2': ('.00205', '.00011'),
           '3': ('.00205', '.00023')}
WAVES = ((0, 0), (2, 0), (1, 1), (0, 2), (2, 2))
PAIRS = [(j, k) for j in range(5) for k in range(j, 5 - j)]
NODES = 64


def ball(value):
    q = Fraction(value)
    return arb(q.numerator) / q.denominator


def channel_terms(rows):
    """Expand the three permutations of the pion invariant amplitude."""
    channels = [defaultdict(Fraction) for _ in range(3)]
    for i, j0, k0, raw in rows:
        if min(i, j0, k0) < 0 or i+j0+k0 > 4:
            raise ValueError('expected a quartic')
        for j, k in sorted({(j0, k0), (k0, j0)}):
            c = Fraction(raw)
            direct, crossed, exchanged = (i, j, k), (j, i, k), (k, j, i)
            channels[0][direct] += 3*c
            for h in (0, 1, 2):
                channels[h][crossed] += c
                channels[h][exchanged] += (-c if h == 1 else c)
    return [{p: c for p, c in terms.items() if c} for terms in channels]


def reduction(terms, parity):
    """Exploit conjugate angular positions in the normalized projection."""
    projected = defaultdict(Fraction)
    for (i, j, k), c in terms.items():
        projected[i, min(j, k), max(j, k)] += c * (parity if j > k else 1)
    return [(i, (j, k), ball(c)) for (i, j, k), c in projected.items()
            if c and (parity == 1 or j != k)]


class Model:
    def __init__(self, path):
        self.digest = sha256(path.read_bytes()).hexdigest()
        rows = json.loads(path.read_text())
        self.terms = channel_terms(rows)
        self.projected = [reduction(g, -1 if h == 1 else 1)
                          for h, g in enumerate(self.terms)]
        self.raw = [[(i, j, k, ball(c)) for (i, j, k), c in ch.items()]
                    for ch in self.terms]
        mass = sum(abs(Fraction(row[3])) for row in rows)
        radius = Fraction(4, 3)
        self.error = ball(4*30*mass*radius**(-(2*NODES-1))/(radius-1))


def thresholds(model, targets):
    field = QQ.algebraic_field(sqrt(6))
    d = field.from_sympy(2*sqrt(6)/3)
    v = (d-2)/(d+2)
    v1 = d/(2*(d+2)**2)
    v2 = d/(32*(d+2)**2) + d/(8*(d+2)**3)

    def as_ball(elem):
        rational, radical = (list(reversed(elem.to_list())) + [0, 0])[:2]
        return ball(Fraction(str(rational))) + ball(Fraction(str(radical)))*arb(6).sqrt()

    out = {}
    for h, terms in enumerate(model.terms):
        a, b, c = field.zero, field.zero, field.zero
        for (_, j, k), coeff in terms.items():
            q = field.convert(QQ(coeff.numerator, coeff.denominator))
            n = j+k
            a += q*v**n
            b += q*(j-k)*v**(n-1)*v1
            c += q*(n*v**(n-1)*v2 + ((j-k)**2-n)*v**(n-2)*v1*v1/2)
        out[h, 0] = a
        out[h, 1] = b*2/3
        out[h, 2] = c*8/15
    for h, raw in zip((0, 2), targets):
        q = Fraction(raw)
        if out[h, 2] != field.convert(QQ(q.numerator, q.denominator)):
            raise ArithmeticError('exact D-wave target')
    s0, s2, p1 = [as_ball(out[k]) for k in ((0, 0), (2, 0), (1, 1))]
    d0, d2 = map(ball, targets)
    if not (ball('.215') < s0 < ball('.219') and
            all(m > 0 for m in (s0+2*s2, s0-s2, -s2, d0+2*d2, d0-d2)) and
            all(abs(v-ball(t)) < ball('.000001') for v, t in
                zip((s0, s2, p1), ('.217', '-.0444', '.0379')))):
        raise ArithmeticError('threshold inequalities')
    return dict(D0=targets[0], D2=targets[1], S0_S2_P1=list(map(str, (s0, s2, p1))))


def powers(x):
    x2 = x*x
    return (1, x, x2, x*x2, x2*x2)


def below(z):
    d = scale()
    def value(value_z):
        root = (4-value_z).sqrt()
        return (d-root)/(d+root)
    # rho(z) increases for real z < 4.
    return value(z.lower()).union(value(z.upper()))


@lru_cache(maxsize=1)
def scale():
    return (arb(8)/3).sqrt()


def cut_rho(s):
    d = scale()
    def point(x):
        k = x-4
        return (d*d-k)/(d*d+k), 2*d*k.sqrt()/(d*d+k)
    a, b = point(s.lower())
    c, e = point(s.upper())
    # Both components decrease for s >= 16 (s-4 > d^2).
    return acb(a.union(c), b.union(e))


@lru_cache(maxsize=1)
def quadrature():
    out = []
    for k in range(NODES//2):
        x, w = arb.legendre_p_root(NODES, k, weight=True)
        if not (0 < x < 1 and w > 0):
            raise ArithmeticError('positive half of Gauss rule')
        out.append(((1-x)/2, (1+x)/2, w/2, w*x/2, w*(3*x*x-1)/4))
    return out


def angular_moments(s):
    moments = [{p: arb(0) for p in PAIRS} for _ in range(3)]
    for left, right, w0, w1, w2 in quadrature():
        t = powers(below((4-s)*left))
        u = powers(below((4-s)*right))
        for j, k in PAIRS:
            a = t[j]*u[k]
            b = t[k]*u[j]
            sym = a+b
            moments[0][j, k] += w0*sym
            moments[2][j, k] += w2*sym
            if j != k:
                moments[1][j, k] += w1*(a-b)
    return moments


def partial_waves(model, rs, moments):
    error = arb(0, model.error)
    rounding = acb(error, error)
    out = {}
    for h, ell in WAVES:
        radial = [arb(0) for _ in range(5)]
        for i, pair, coeff in model.projected[h]:
            radial[i] += coeff*moments[ell][pair]
        out[h, ell] = sum((q*r for q, r in zip(radial, rs)), acb(0)) + rounding
    return out


def adler(models):
    signs = {}
    for label, h, expected in (('.360', 0, -1), ('.376', 0, 1),
                                ('2.036', 2, 1), ('2.044', 2, -1)):
        s = ball(label)
        rs, moments = powers(acb(below(s))), angular_moments(s)
        for name, m in models.items():
            value = partial_waves(m, rs, moments)[h, 0].real
            if not expected*value > 0:
                raise ArithmeticError(f'Adler endpoint {label}: {name} {value}')
            signs.setdefault(name, {})[label] = str(value)
    return signs


def margins(s, models):
    phase = (1-4/s).sqrt()
    rs = powers(cut_rho(s))
    moments = angular_moments(s)
    rt = powers(below(arb(1)))
    ru = powers(below(3-s))
    z = 1+2/(s-4)
    p = [arb(1), z, (3*z*z-1)/2]
    all_margins = []
    for m in models.values():
        waves = partial_waves(m, rs, moments)
        disks = [a.imag-phase*(a.real*a.real+a.imag*a.imag) for a in waves.values()]
        tails = []
        for h, raw in enumerate(m.raw):
            forward = sum((co*rt[j]*ru[k]*rs[i].imag for i, j, k, co in raw if i), arb(0))
            subtotal = sum(((2*l+1)*p[l]*a.imag for (isospin, l), a in waves.items()
                            if isospin == h), arb(0))
            tails.append(forward-subtotal)
        all_margins.append((disks, tails))
    return all_margins


def verify(base):
    models = {n: Model(base/'family'/n/'rational.json') for n in TARGETS}
    receipt = {'precision_bits': ctx.prec, 'gauss_order': NODES, 'energy': [16, 100],
               'strict_lower_bound_each_accepted_inequality': '1/1000000000',
               'models': {n: dict(rational_sha256=m.digest,
                                    quadrature_error_upper=str(m.error.abs_upper()),
                                    **thresholds(m, TARGETS[n])) for n, m in models.items()}}
    for n, endpoints in adler(models).items():
        receipt['models'][n]['Adler_endpoints'] = endpoints
    floor = ball('0.000000001')
    todo = [(Fraction(16), Fraction(100), 0)]
    count = max_depth = 0
    covered = Fraction(0)
    smallest = [float('inf'), float('inf')]
    while todo:
        left, right, depth = todo.pop()
        s = ball(left).union(ball(right))
        slack = margins(s, models)
        if all(m > floor for pair in slack for group in pair for m in group):
            count += 1
            max_depth = max(max_depth, depth)
            covered += right-left
            for j in range(2):
                smallest[j] = min(smallest[j], *(float(x.lower()) for q in slack for x in q[j]))
            if count % 1000 == 0:
                print('verified cells', count, 'through s', float(right), flush=True)
            continue
        if depth >= 24:
            raise ArithmeticError(f'unresolved interval {left} to {right}')
        middle = (left+right)/2
        todo.extend(((middle, right, depth+1), (left, middle, depth+1)))
    if covered != 84:
        raise ArithmeticError('incomplete exact partition')
    receipt.update(energy_cells=count, maximum_dyadic_depth=max_depth,
                   exact_sum_of_widths=str(covered), minimum_lower_endpoints_approx=smallest)
    return receipt


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    ctx.prec = 160
    report = json.dumps(verify(Path(__file__).resolve().parent), indent=2) + '\n'
    if args.output:
        args.output.write_text(report)
    print(report, end='')
