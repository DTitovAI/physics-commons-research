"""Validate a lower witness by rational polynomial differential inequalities.

Requires python-flint. No floating point integration is used to certify the tube.
"""
from pathlib import Path
import json
import sys
from flint import fmpq as Q, fmpq_poly as P

WC = Q(37, 40)
END = Q(69, 40)
EPS = Q(1, 10**18)
PROFILE_WIDTH = Q(1, 10**40)
FACE_RESERVE = Q(1, 10**26)
XI = P([0, 1])


def positive(poly, label):
    """Bound each nonconstant monomial on [0,1]. Bisect exactly if needed."""
    stack = [(poly, 0)]
    leaves = 0
    while stack:
        p, depth = stack.pop()
        coef = p.numer().coeffs()
        if coef and coef[0] + sum(min(c, 0) for c in coef[1:]) > 0:
            leaves += 1
            continue
        if depth == 24 or p(0) <= 0 or p(1) <= 0:
            raise ValueError(f'{label}: could not certify a strictly positive sign (depth {depth})')
        stack.extend([(p(XI/2), depth+1), (p((1+XI)/2), depth+1)])
    return leaves


def check(path):
    data = json.loads(path.read_text())
    count, scale, cells = data['pieces'], data['scale'], data['coefficients']
    if len(cells) != count or count < 1 or scale <= 0:
        raise ValueError('invalid segmentation')
    if not (3*512*PROFILE_WIDTH < FACE_RESERVE and 512*PROFILE_WIDTH < 72*EPS):
        raise ValueError('insufficient reserve for the smooth profile')
    e0, sl, sh = Q(1,2), Q(85,100), Q(101,100)
    if not (Q(1,10)**2 < e0**2*(1-WC*sh**2) and e0**2*(1-WC*sl**2) < Q(3,10)**2
            and e0**2*(1-WC) < Q(14,100)**2 and Q(9,10)**2 < WC):
        raise ValueError('energy range')
    if not (PROFILE_WIDTH < Q(1,100) and Q(49,100)**2 - Q(3,10)**2 > Q(1,3)**2
            and 2*Q(51,100)**2+3*Q(51,100)**3 < 4 and 3*Q(51,100)**2 < 4
            and Q(14,10)**4/(e0**3*Q(9,10)) < 64 and 64*(4+1) < 512):
        raise ValueError('moment perturbation budget')
    if Q(35,16)*(1-1+Q(3,5)-Q(1,7)) != 1:
        raise ValueError('bump normalization')
    h = END/count
    start_a = start_s = Q(1)
    counts = {}
    for i, (aa, ss) in enumerate(cells):
        z = h*(i+XI)
        a, s = P(aa)/scale, P(ss)/scale
        if a(0) != start_a or s(0) != start_s:
            raise ValueError(f'discontinuous tube at cell {i}')
        start_a, start_s = a(1), s(1)
        ea = 72*EPS*(1+z)**13
        es = EPS*(1+z)**17
        a0, a1, s0, s1 = a-ea, a+ea, s-es, s+es
        predicates = {'mass positive': a0, 'speed above 0.85': s0-Q(85,100),
                      'speed below 1.01': Q(101,100)-s1,
                      'speed below cutoff': 1-WC*s1**2,
                      'static metric': 1-2*z*a1}
        for label, side, sa, aa, ao in [('upper', 1, s1, a1, a0), ('lower', -1, s0, a0, a1)]:
            w = WC*sa**2
            b = 1-w
            dn = (1-WC)**2*sa   # D(sa)=dn/b^2
            mass_face = (2*z*aa.derivative()/h+3*aa)*b**2-3*dn
            speed_face = (2*WC*sa*(1-2*z*ao)*b*sa.derivative()/h
                          + b**2*ao + w*dn)
            predicates[label+' mass face'] = side*mass_face-FACE_RESERVE
            predicates[label+' speed face'] = side*speed_face-FACE_RESERVE
        for label, poly in predicates.items():
            counts[label] = counts.get(label, 0)+positive(poly, f'{i} {label}')
    lower, upper = [2*END*(start_a+sign*72*EPS*(1+END)**13) for sign in (-1,1)]
    if not (Q(494853008, 10**9) < lower <= upper < Q(494853009, 10**9)):
        raise ValueError(f'endpoint assertion failed: {lower}, {upper}')
    print(f'{count} contiguous cells from 0 through {END}. All exact sign checks passed.')
    for label, count in counts.items():
        print(f'{label}: {count} positive polynomial interval(s)')
    print('Admissible continuous-profile equilibrium at the endpoint: 0.494853008 < 2m/r < 0.494853009')
    print('Exact lower tube endpoint:', lower)
    print('Exact upper tube endpoint:', upper)


if __name__=='__main__':
    path = Path(sys.argv[1]) if len(sys.argv)==2 else Path(__file__).with_name('mono-tube.json')
    check(path)
