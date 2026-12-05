"""Replay every spectral certificate and check the dependencies between claims."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

from flint import ctx
from audit import audit
from count_scalars import verify as count
from multiplicity import verify as isolate
from rebuild import build


def read(path):
    return json.loads(path.read_text())


def covers(intervals, left, right, threshold):
    """Do already proved first-primary bounds imply this prerequisite everywhere?"""
    position = left
    for low, high, gap in sorted(intervals):
        if gap > threshold or high < position or low > position:
            continue
        if high >= right:
            return True
        position = high
    return False


def check(root):
    plan = read(root / 'claims.json')
    charge = Fraction(plan['point_charge'])
    first_intervals = []
    primary_results = []
    bounds = {}
    for item in plan['primary']:
        low, high = map(Fraction, item['charges'])
        gap = Fraction(item['gap'])
        coeffs = read(root / item['file'])
        primary_results.append(audit(coeffs, low, high, gap))
        first_intervals.append((low, high, gap))
        if low <= charge <= high:
            bounds[1] = min(bounds.get(1, gap), gap)
    if 1 not in bounds:
        raise ValueError('missing first-primary bound at the reference charge')

    binary = read(root / 'submission' / 'certificate.json')
    if binary != build(read(root / plan['primary'][0]['file'])):
        raise ValueError('the project input differs from its rational source')

    isolation_results = []
    for filename in plan['unique_scalar_tests']:
        data = read(root / filename)
        if Fraction(data['charge']) != charge or bounds[1] > Fraction(data['first_threshold']):
            raise ValueError('missing first-primary prerequisite for the uniqueness test')
        result = isolate(data)
        isolation_results.append(result)
        if result['covers_all_possible_first_dimensions']:
            gap = Fraction(data['second_threshold'])
            bounds[2] = min(bounds.get(2, gap), gap)

    count_results = []
    by_file = {}
    for filename in plan['scalar_counts']:
        data = read(root / filename)
        low, high = map(Fraction, data.get('charge_interval', [data.get('charge')] * 2))
        for index, value in enumerate(data.get('known_scalar_upper_bounds', []), 1):
            threshold = Fraction(value)
            if low == high == charge and index in bounds and bounds[index] <= threshold:
                continue
            if index == 1 and covers(first_intervals, low, high, threshold):
                continue
            raise ValueError(f'{filename} lacks a certified bound for scalar {index}')
        result = count(data)
        count_results.append(result)
        by_file[filename] = result
        if low <= charge <= high:
            threshold = Fraction(data['scalar_threshold'])
            for index in range(1, result['number_at_least_counting_multiplicity'] + 1):
                bounds[index] = min(bounds.get(index, threshold), threshold)

    disjoint_results = []
    for item in plan.get('disjoint_scalar_windows', []):
        left, right = map(Fraction, item['charges'])
        previous = Fraction(item['first_gap'])
        if not covers(first_intervals, left, right, previous):
            raise ValueError('missing lightest scalar for the disjoint windows')
        intervals = [['0', str(previous)]]
        counts = [1]
        for name in item['count_files']:
            result = by_file[name]
            low, high = map(Fraction, result['charge_interval'])
            lower = Fraction(result['scalar_dimension_at_least'])
            upper = Fraction(result['scalar_dimension_strictly_below'])
            if low > left or high < right or lower < previous:
                raise ValueError('incompatible disjoint-window certificates')
            intervals.append([str(lower), str(upper)])
            counts.append(result['number_at_least_counting_multiplicity'])
            previous = upper
        disjoint_results.append({'charges': [str(left), str(right)], 'windows': intervals,
                                 'counts_at_least': counts, 'distinct_dimensions_at_least': len(counts)})

    if any(i not in bounds for i in range(1, 6)):
        raise ArithmeticError('incomplete five-scalar verification')
    return {
        'independent_verification': 'passed',
        'point_charge': str(charge),
        'strict_upper_bounds_in_order': [str(bounds[k]) for k in sorted(bounds)],
        'primary_certificates': primary_results,
        'unique_scalar_tests': isolation_results,
        'count_certificates': count_results,
        'disjoint_scalar_windows': disjoint_results
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parent)
    options = parser.parse_args()
    ctx.prec = 896
    print(json.dumps(check(options.root), indent=2))
