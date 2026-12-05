"""Lower-bound the number of nonvacuum scalar primaries in a dimension interval."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
from flint import ctx
from audit import real, verify_bound
from multiplicity import profile, combined_count


def verify(data):
    charges = [Fraction(x) for x in data.get('charge_interval', [data.get('charge')]*2)]
    threshold = Fraction(data['scalar_threshold'])
    lower_edge = Fraction(data.get('scalar_lower_edge', 0))
    want = data['number_at_least']
    if len(charges) != 2 or not 1 < charges[0] <= charges[1] or not 0 <= lower_edge < threshold or type(want) is not int or want < 1:
        raise ValueError('invalid central charge or scalar count')
    record = data['functional']
    if record['weight'] != 0 or record['integer_rhs'] != want or data['denominator'] <= 0:
        raise ValueError('scalar-only count with matching integer lower bound required')
    known = [Fraction(t) for t in data.get('known_scalar_upper_bounds', [])]
    if any(t <= 0 or t > threshold for t in known):
        raise ValueError('known scalars must lie inside the counted interval')
    enclosure = verify_bound(record, data['denominator'], Fraction(8), Fraction(0),
                             charges[0], charges[1], scalar_window=threshold, scalar_start=lower_edge,
                             check_vacuum=not known)
    leaves = 0
    if known:
        pf = profile({'functional':record},charges[1],data['denominator'])
        # At the upper endpoint, increasing d by (c_hi - c)/12
        # exactly reproduces the bulk scalar contribution at charge c.
        shift = (charges[1] - charges[0]) / 12
        vacuum_lower = pf[0] if not shift else real(enclosure[0])
        # Each combined_count includes one vacuum at the reference charge.
        pending = [([(Fraction(0), edge) for edge in known], 0)]
        while pending:
            box,depth = pending.pop()
            bound = vacuum_lower + sum(combined_count(pf,lo,hi+shift)-pf[0] for lo,hi in box)
            inside_guaranteed = 0 if lower_edge else len(known)
            if bound > want-inside_guaranteed-1:
                leaves += 1
                continue
            if depth >= 36:
                raise ArithmeticError(f'no strict count bound on {box}')
            j = max(range(len(box)),key=lambda i:(box[i][1]-box[i][0])/known[i])
            left,right=box[j];mid=(left+right)/2
            for sub in [(left,mid),(mid,right)]:
                small=box.copy();small[j]=sub;pending.append((small,depth+1))
    return {'certified': True, 'charge_interval': [str(c) for c in charges],
            'scalar_dimension_at_least': str(lower_edge),
            'scalar_dimension_strictly_below': str(threshold),
            'number_at_least_counting_multiplicity': want, 'vacuum_enclosure': enclosure,
            'assumed_scalar_upper_bounds': [str(t) for t in known], 'light_dimension_boxes': leaves}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificate', type=Path)
    args = parser.parse_args()
    ctx.prec = 896
    print(json.dumps(verify(json.loads(args.certificate.read_text())), indent=2))
