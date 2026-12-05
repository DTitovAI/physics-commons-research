"""Independent Arb proof of a signed spin-one integrality exclusion for bosonic 2D CFTs."""

import argparse
from decimal import Decimal
from fractions import Fraction
from math import comb, factorial
import json
from pathlib import Path

from flint import arb, arb_poly, ctx, fmpq


def real(value):
    value = Fraction(value)
    return arb(fmpq(value.numerator, value.denominator))


def hull(left, right):
    return left.union(right)


def laguerre_basis(order, shift):
    # The argument is 4 pi (t - b) at the upper central-charge endpoint.
    argument = arb_poly([-4 * arb.pi() * shift, 4 * arb.pi()])
    half = real(Fraction(1, 2))
    polynomials = [arb_poly([1]), half - argument]
    for n in range(1, order):
        next_polynomial = ((2*n + half - argument) * polynomials[n]
                           - (n - half) * polynomials[n-1]) * (arb(1)/(n+1))
        polynomials.append(next_polynomial)
    return polynomials


def signed_spin_polynomial(basis, entries, orientation):
    """Return coefficients in k of P(k,t) for |spin| = k and min(h,hbar) = t."""
    degree = len(basis) - 1
    factors = [arb_poly() for _ in range(degree+1)]
    for left, right, value in entries:
        m, n = (left, right) if orientation > 0 else (right, left)
        factors[m] += value * basis[n]
    rows = [arb_poly() for _ in range(degree+1)]
    for m in range(degree+1):
        derivative = basis[m]
        for j in range(m+1):
            rows[j] += derivative * factors[m] * (arb(1)/factorial(j))
            derivative = derivative.derivative()
    return rows


def at_spin(rows, spin):
    result = arb_poly()
    for row in reversed(rows):
        result = result * spin + row
    return result


def shift_spin(rows, start):
    return [sum((comb(i,j) * start**(i-j) * rows[i] for i in range(j,len(rows))),
                arb_poly()) for j in range(len(rows))]


def positive_segment(polynomial, lo, hi, weight=0, amplitude=None, strict=False):
    """Center a Taylor model on each interval and enclose it with Arb."""
    pending = [(lo, hi, 0)]
    slope = 4 * arb.pi()
    terms = 26
    while pending:
        left, right, depth = pending.pop()
        mid = (left + right) / 2
        radius = real((right-left)/2)
        if weight and right-left > Fraction(1,2):
            pending.extend(((left,mid,depth+1), (mid,right,depth+1)))
            continue
        centered = polynomial(arb_poly([real(mid),1]))
        if weight:
            exp_mid = weight * amplitude * (slope * real(mid)).exp()
            coeff = [exp_mid]
            for j in range(1, terms+1):
                coeff.append(coeff[-1] * slope / j)
            centered += arb_poly(coeff)
            # Absolute Lagrange remainder of exp(4 pi z) for |z| <= radius.
            delta = slope * radius
            error = abs(exp_mid) * delta.exp() * delta**(terms+1) / factorial(terms+1)
        else:
            error = arb(0)
        enclosure = centered(hull(-radius,radius)) - error
        passed = enclosure > 0 if strict else enclosure >= 0
        if passed:
            continue
        if depth >= 48 or centered[0] + error < 0:
            raise ArithmeticError(f"sign failed on [{left}, {right}]")
        pending.extend(((left,mid,depth+1), (mid,right,depth+1)))


def positive_halfline(polynomial, start):
    if len(polynomial) == 0:
        return
    # Positive Taylor coefficients at the far endpoint cover the infinite ray.
    # The finite prefix is checked by continuous interval enclosures.
    end = max(Fraction(2), start+1)
    for _ in range(14):
        shifted = polynomial(arb_poly([real(end),1]))
        if all(coefficient >= 0 for coefficient in shifted.coeffs()):
            positive_segment(polynomial,start,end)
            return
        end *= 2
    raise ArithmeticError("the polynomial tail could not be certified")


def verify_bound(item, scale, edge, gap, charge_lo, charge_hi, check_vacuum=True, moving=False,
                 scalar_window=None, scalar_start=Fraction(0)):
    order = item['order']
    coefficients = item['laguerre_numerators']
    indices = [(m,d-m) for d in range(1,order+1,2) for m in range(d+1)]
    if len(indices) != len(coefficients):
        raise ValueError("Laguerre coefficient count mismatch")
    entries = [(m,n,real(Fraction(z,scale))) for (m,n),z in zip(indices,coefficients) if z]
    K = item['spin_tail']
    weight = item['weight']
    rhs = item['integer_rhs']
    allowed_weights = (0,) if scalar_window is not None else (-1, 1)
    if scalar_window is not None and (gap != 0 or not 0 <= scalar_start < scalar_window):
        raise ValueError("the scalar-count certificate uses no assumed spectral gap")
    if K < 3 or weight not in allowed_weights or not isinstance(rhs, int):
        raise ValueError("unsupported signed-count inequality")

    b = real((charge_hi-1)/24)
    eps = (charge_hi-charge_lo)/24
    u = hull(arb(0), real(eps))
    basis = laguerre_basis(order,b)
    rows = {sign:signed_spin_polynomial(basis,entries,sign) for sign in (1,-1)}
    pi2 = 2 * arb.pi()
    q = (-pi2).exp()
    one_plus_x = arb_poly([1,1])

    scalar = at_spin(rows[1],0)
    vacuum = (scalar - q*(at_spin(rows[1],1) + at_spin(rows[-1],1))
              + q*q * scalar(one_plus_x))
    if check_vacuum:
        positive_segment(vacuum, Fraction(0), eps, 1-rhs, (-2*pi2*b).exp(), strict=True)

    def current(first, second):
        return first - q * second(one_plus_x)

    for sign, oriented in rows.items():
        for k in range(0 if sign==1 else 1,K):
            poly = at_spin(oriented,k)
            start = max(Fraction(0),(gap-k)/2)
            if k == 0 and scalar_window is not None:
                # Both inequalities hold at a boundary, so the right end is open.
                # Scalars below a positive physical left endpoint can shift right
                # by up to eps in the reference-charge t coordinate.
                cutoff = scalar_window/2
                if scalar_start:
                    positive_segment(poly, start, scalar_start/2 + eps)
                positive_segment(poly, scalar_start/2, cutoff, 1, (-2*pi2*b).exp())
                positive_halfline(poly, cutoff)
            elif sign == 1 and k == 1:
                cutoff = (edge-1)/2
                # At the upper charge endpoint the whole range shifts to the right
                # by u at lower charges. Extend a fixed negative-indicator window.
                # A moving physical edge E(c)=E(hi)-(hi-c)/12 is already aligned.
                correction_end = cutoff + (eps if weight < 0 and not moving else 0)
                amplitude = (pi2 * (k-2*b)).exp()
                positive_segment(poly, start, correction_end, weight, amplitude)
                positive_halfline(poly, cutoff)
            else:
                positive_halfline(poly, start)
            if k:
                current_poly = current(poly,at_spin(oriented,k-1))
                chiral_weight = weight if sign*k==1 else -weight if sign*k==2 else 0
                positive_segment(current_poly, Fraction(0), eps, chiral_weight, (pi2*(k-2*b)).exp())
        higher = shift_spin(oriented,K)
        predecessor = shift_spin(oriented,K-1)
        for coefficient in higher:
            positive_halfline(coefficient, Fraction(0))
        chiral_tail = arb_poly([current(a,d)(u) for a,d in zip(higher,predecessor)])
        positive_halfline(chiral_tail, Fraction(0))
    pieces = 128 if eps else 1
    ranges = []
    for i in range(pieces):
        span = hull(real(eps*i/pieces),real(eps*(i+1)/pieces))
        ranges.append((2*pi2*(b-span)).exp() * vacuum(span))
    precision = 10**9
    low = min(int((z.lower()*precision).floor().unique_fmpz()) for z in ranges)
    high = max(int((z.upper()*precision).ceil().unique_fmpz()) for z in ranges)
    return [format(Decimal(v)/precision, 'f') for v in (low,high)]


def audit(data, charge_lo, charge_hi, gap):
    if not (1 < charge_lo <= charge_hi and 0 < gap < 1):
        raise ValueError("invalid charge interval or gap")
    edge = Fraction(data['window_end'])
    scale = data['decimal_denominator']
    bounds = data['functionals']
    if edge <= 3 or scale <= 0 or sorted((w['weight'],w['integer_rhs']) for w in bounds) != [(-1,-3),(1,4)]:
        raise ValueError("expected the two opposite integer bounds")
    moving = data.get("moving_window", False)
    values = [verify_bound(item,scale,edge,gap,charge_lo,charge_hi, moving=moving) for item in bounds]
    return {'certified':True, 'delta_strictly_below':str(gap),
            'central_charge_closed_interval':[str(charge_lo),str(charge_hi)],
            'window_end_at_upper_charge':str(edge),'moving_window':moving,'integer_lower':4,'integer_upper':3,
            'vacuum_enclosures':values}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('coefficients',type=Path)
    parser.add_argument('charge_lo',type=Fraction)
    parser.add_argument('charge_hi',type=Fraction)
    parser.add_argument('gap',type=Fraction)
    args = parser.parse_args()
    ctx.prec = 896
    print(json.dumps(audit(json.loads(args.coefficients.read_text()),args.charge_lo,args.charge_hi,args.gap)))
