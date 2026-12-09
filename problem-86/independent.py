"""Second replay. Requires SymPy. Uses a separate flux derivation and Taylor bounds."""
from math import comb
from pathlib import Path
import json
import sys
import sympy as sp


def polynomials(data):
    # Here z=u-2 and s=2w-1. Both range over [-1,1].
    z, s = sp.symbols('z s')
    u, w = 2+z, (1+s)/2
    den = 100000000 + 119686210*z + 21653142*z**2 - 8209590*z**3
    base = 34116313 + 15807924*z - 30708411*z**2 - 18336774*z**3 - 877885*z**4
    unit = sp.Rational(1, data['denominator'])
    coeff = data['chebyshev']
    cross = sum(c*sp.chebyshevt(i, z)*sp.chebyshevt(j, s)
                for i, row in enumerate(coeff) for j, c in enumerate(row))
    num = base + unit*(data['center_pad'] + data['endpoint_shift']*(1-z)/2)*den
    num += 100000000*unit*(1-z*z)*cross
    # Differentiate B(x,u,w)=den*x-num, which vanishes at contact.
    Bu = num*sp.diff(den, z) - den*sp.diff(num, z)  # den times B_u at contact
    Bw = -2*den*sp.diff(num, s)                    # den times B_w at contact
    clock = 6*w*(den-num)
    # clock is a positive rescaling of time on matter (w>0).
    vx = clock*num*(u-1)                          # den times clock*x'
    vu = clock*u*(3-u) - (3*w+1)*u*num*(3+u*w)  # clock*u', excess zero
    vw = 2*w*(w-1)*num*(3+u*w)                   # clock*w', excess zero
    inward = -(den*vx + Bu*vu + Bw*vw)           # -den*clock*B'
    # Coefficient of excess in -B' has the sign of u*Bu-w*Bw.
    tests = {'denominator': den, 'numerator': num, 'upper': den-num,
             'decreasing': Bu, 'excess': u*Bu-w*Bw, 'inward': inward}
    peak = sp.cancel(num.subs(z, -1)/den.subs(z, -1))
    if not peak.is_Rational or not sp.Rational(3,7) < peak < sp.Rational(1,2):
        raise ValueError('endpoint check failed')
    for name, expr in tests.items():
        _, polynomial = sp.Poly(expr, z, s, domain=sp.QQ).clear_denoms(convert=True)
        yield name, {(i,j): int(c) for (i,j),c in polynomial.terms()}
    print('Endpoint:', peak)


def shift_half(poly, axis, sign):
    """Exact Taylor expansion after replacing one centered variable by (x +/- 1)/2."""
    degree = max(p[axis] for p in poly)
    result = {}
    for (i,j),c in poly.items():
        power = (i,j)[axis]
        c *= 2**(degree-power)
        for k in range(power+1):
            key = (k,j) if axis == 0 else (i,k)
            result[key] = result.get(key,0) + c*comb(power,k)*sign**(power-k)
    return {key:value for key,value in result.items() if value}


def taylor_check(name, polynomial):
    stack = [(polynomial, 0)]
    leaves = depth_max = 0
    while stack:
        poly, depth = stack.pop()
        center = poly.get((0,0),0)
        # Positive terms even in both variables can only increase the value.
        error = sum(abs(c) for (i,j),c in poly.items()
                    if (i or j) and (c<0 or i%2 or j%2))
        if center > error:
            leaves += 1
            depth_max = max(depth_max, depth)
            continue
        if center <= 0 or depth >= 54:
            raise ValueError(f'{name}: unresolved or nonpositive at depth {depth}')
        axis = depth%2 if any(j for i,j in poly) else 0
        stack.extend((shift_half(poly, axis, sign), depth+1) for sign in (-1,1))
    print(f'{name}: positive ({leaves} Taylor boxes, depth {depth_max})', flush=True)


if __name__=='__main__':
    path = Path(sys.argv[1]) if len(sys.argv)==2 else Path(__file__).with_name('pressure.json')
    for label, poly in polynomials(json.loads(path.read_text())):
        taylor_check(label, poly)
