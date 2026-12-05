"""Certify exclusions for a unique primary below a second spectral threshold."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

from flint import arb, arb_poly, ctx
from audit import at_spin, hull, laguerre_basis, real, signed_spin_polynomial, verify_bound


def profile(record, charge, denominator):
    item = record["functional"]
    order = item["order"]
    b = real((charge-1)/24)
    basis = laguerre_basis(order, b)
    indices = [(i, degree-i) for degree in range(1, order+1, 2) for i in range(degree+1)]
    numerators = item['laguerre_numerators']
    if len(numerators) != len(indices):
        raise ValueError("number of coefficients")
    entries = [(i, j, real(Fraction(z, denominator))) for (i, j), z in zip(indices, numerators) if z]
    plus = signed_spin_polynomial(basis, entries, 1)
    minus = signed_spin_polynomial(basis, entries, -1)
    scalar = at_spin(plus, 0)
    q = (-2*arb.pi()).exp()
    vacuum_poly = scalar(0) - q*(at_spin(plus, 1)(0)+at_spin(minus, 1)(0)) + q*q*scalar(1)
    normalization = (4*arb.pi()*b).exp()
    vacuum = normalization * vacuum_poly
    return vacuum, normalization, scalar


def combined_count(profile_data, left, right):
    vacuum, normalization, scalar = profile_data
    mid = real((left+right)/4)
    radius = real((right-left)/4)
    displacement = hull(-radius, radius)
    at_mid = scalar(arb_poly([mid, 1]))
    exponential = (-4*arb.pi()*(mid+displacement)).exp()
    return vacuum + normalization*exponential*at_mid(displacement)


def covers(records, profiles, indices, left, right):
    lower, upper = [], []
    for i in indices:
        row = records[i]
        val = combined_count(profiles[i], left, right)
        window = Fraction(row['window_end'])
        if row['functional']['weight'] == 1:
            lower.append((window, int(val.lower().ceil().unique_fmpz()), i))
        else:
            upper.append((window, int((-val).upper().floor().unique_fmpz()), i))
    for window_l, limit_l, i in lower:
        for window_u, limit_u, j in upper:
            if window_l <= window_u and limit_l > limit_u:
                return i, j
    return None


def verify(data):
    charge = Fraction(data['charge'])
    heavy = Fraction(data['second_threshold'])
    cutoff = Fraction(data['first_threshold'])
    scale = data['denominator']
    records = data['records']
    if not (1 < charge and 0 < cutoff < heavy < 1 and isinstance(scale, int) and scale > 0):
        raise ValueError("invalid thresholds")
    # The accompanying primary certificate proves there is a scalar below cutoff.
    profiles = []
    for row in records:
        window = Fraction(row['window_end'])
        if window <= 3:
            raise ValueError("invalid signed window")
        verify_bound(row['functional'], scale, window, heavy, charge, charge, check_vacuum=False)
        profiles.append(profile(row, charge, scale))
    segments = [(Fraction(lo), Fraction(hi)) for lo, hi in data['test_intervals']]
    if not segments or any(not 0 <= lo < hi <= cutoff for lo,hi in segments):
        raise ValueError("invalid scalar dimension range")
    reached = set()
    total = 0
    for left, right in segments:
        pending = [(left, right, 0)]
        while pending:
            lo, hi, depth = pending.pop()
            found = covers(records, profiles, range(len(records)), lo, hi)
            if found is not None:
                reached.update(found)
                total += 1
            elif depth < 26:
                middle = (lo+hi)/2
                pending.extend([(lo, middle, depth+1), (middle, hi, depth+1)])
            else:
                raise ArithmeticError(f"no certified integer contradiction on [{lo}, {hi}]")
    full = segments == [(Fraction(0), cutoff)]
    return {'certified': True, 'central_charge': str(charge), 'second_threshold': str(heavy),
            'first_threshold': str(cutoff), 'excluded_unique_scalar_intervals': data['test_intervals'],
            'covers_all_possible_first_dimensions': full, 'proof_subintervals': total,
            'functionals_used': sorted(records[i]['name'] for i in reached)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('profile', type=Path)
    options = parser.parse_args()
    ctx.prec = 896
    print(json.dumps(verify(json.loads(options.profile.read_text())), indent=2))
