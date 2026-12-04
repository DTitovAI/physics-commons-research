"""Exact-rational outward bounds for the missing photon-count tail at T=1."""
import json
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

from moments import outward


def thermal_completion(verdict):
    intervals = [[Q(x) for x in pair] for pair in verdict['count_probability_intervals']]
    assert verdict['valid'] and len(intervals) == 7
    r = len(intervals) - 1
    # Alternating Taylor enclosure of 1 - exp(-1), rounded only at final display.
    exp_hi = sum(Q((-1)**i, factorial(i)) for i in range(49))
    exp_lo = exp_hi - Q(1, factorial(49))
    pl, ph = 1 - exp_hi, 1 - exp_lo
    ul, uh = pl / (1 + pl), ph / (1 + ph)
    assert 2 * r + 1 > 4 + 8 * ph
    assert 2 * uh**(r + 1) < intervals[-1][0]
    b1 = [Q(x) for x in verdict['inactivity_bound_interval']]
    capped_mu = [sum(i * bounds[j] for i, bounds in enumerate(intervals)) for j in (0, 1)]
    capped_s2 = [sum(i*i * bounds[j] for i, bounds in enumerate(intervals)) for j in (0, 1)]

    def tail(u):
        first = u**(r + 1) / (1 - u)
        return first, first * (2 * r + 1 + 2 * u / (1 - u))

    tl, th = tail(ul), tail(uh)
    extrema = []
    for multiplier in (1, 2):
        low = (capped_s2[0] + multiplier * tl[1]) / (capped_mu[1] + multiplier * th[0])**2 - 1
        high = (capped_s2[1] + multiplier * th[1]) / (capped_mu[0] + multiplier * tl[0])**2 - 1
        extrema.append([low, high])
    both = [extrema[0][0], extrema[1][1]]
    relative = [both[0] / b1[1], both[1] / b1[0]]
    values = {'minimum over compatible tails': extrema[0], 'maximum over compatible tails': extrema[1],
              'forced interval for true relative variance': both, 'in units of inactivity': relative}
    return {k: [outward(10**10, v[0]), outward(10**10, v[1], True)] for k, v in values.items()}


if __name__ == '__main__':
    source = Path(__file__).with_name('six-bin-check.json')
    print(json.dumps(thermal_completion(json.loads(source.read_text())), indent=2))
