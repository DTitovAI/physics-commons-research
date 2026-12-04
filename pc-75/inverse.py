"""Independent exact ODE checks for the normalized single-donor glitch inverse.

Standard Python 3.8+. Prints JSON. No fitted parameters or observational data.
"""

import json
import math
import random
from fractions import Fraction as Q


def inertia_ratios(rates, poles):
    return [
        math.prod(lam - rate for lam in poles)
        / (rate * math.prod(other - rate for other in rates if other != rate))
        for rate in rates
    ]


def residues(zeros, poles):
    return [
        math.prod((zero - lam for zero in zeros), start=Q(1))
        / math.prod(other - lam for other in poles if other != lam)
        for lam in poles
    ]


def verify_ode(rates, inertias, donor, poles, weights):
    # Direct differentiation of the original angular velocity equations.
    # Set I_c=J=1. Vector entries are normalized angular velocities.
    state = [Q(1)] + [Q(-1) / inertia if i == donor else Q(0)
                        for i, inertia in enumerate(inertias)]
    for order in range(2 * len(rates) + 2):
        assert state[0] == sum(b * (-lam)**order for b, lam in zip(weights, poles))
        assert state[0] + sum(a * v for a, v in zip(inertias, state[1:])) == 0
        flows = [r * (v - state[0]) for r, v in zip(rates, state[1:])]
        state = [sum(a * f for a, f in zip(inertias, flows))] + [-f for f in flows]


def test_family(rates, poles):
    n = len(rates)
    numerators = []
    for j in range(n):
        zeros = rates[:j] + rates[j+1:]
        numerators.append(set(zeros))
        weights = residues(zeros, poles)
        area = sum(b / lam for b, lam in zip(weights, poles))
        assert sum(weights) == 1 and area > 0
        assert [b < 0 for b in weights] == [k < j for k in range(n)]
        left, right = poles[j-1] if j else Q(0), poles[j]
        # Different bare rates for the same donor index give the same trace.
        for rate in sorted({rates[j], (2*left + right)/3, (left + 2*right)/3}):
            candidate = rates[:j] + [rate] + rates[j+1:]
            inertias = inertia_ratios(candidate, poles)
            assert all(a > 0 for a in inertias)
            total = 1 + sum(inertias)
            assert 1/total == rate * area
            G_at_minus_r = sum(b/(lam-rate) for b,lam in zip(weights, poles))
            assert inertias[j]/total == area/G_at_minus_r
            verify_ode(candidate, inertias, j, poles, weights)
    for i in range(n):
        for j in range(i):
            united = numerators[i] | numerators[j]
            assert united == set(rates)
            assert united - numerators[i] == {rates[i]}
            assert united - numerators[j] == {rates[j]}


def test_from_measurements(rng):
    # Start with randomly generated measured residues, independent of bare rates.
    count = 0
    for n in range(1,8):
        poles = list(map(Q,range(1,n+1)))
        for j in range(n):
            for _ in range(8):
                weights = [-Q(rng.randrange(1,11),100*n*n) for _ in range(j)]
                positive = [Q(rng.randrange(1,20)) for _ in range(n-j)]
                weights += [(1-sum(weights))*b/sum(positive) for b in positive]
                assert sum(weights)==1 and sum(b/l for b,l in zip(weights,poles))>0
                def numerator(x):
                    return sum(b*math.prod(k-x for k in poles if k!=l) for b,l in zip(weights,poles))
                endpoints = [Q(0)] + poles
                for i in range(n):
                    a,b = endpoints[i:i+2]
                    assert (numerator(a)*numerator(b)<0) == (i!=j)
                count += 1
    return count


def main():
    rng = random.Random(75)
    star_count = trace_count = pair_count = 0
    for n in range(1, 8):
        for _ in range(22):
            ordered = list(map(Q, sorted(rng.sample(range(1, 90), 2*n))))
            test_family(ordered[::2], ordered[1::2])
            star_count += 1
            trace_count += n
            pair_count += n*(n-1)//2
    poles, zeros = list(map(Q, (2,5,10))), list(map(Q, (1,8)))
    weights = residues(zeros, poles)
    area = sum(b/lam for b,lam in zip(weights, poles))
    examples = {}
    for donor in (3,4):
        rates = [zeros[0], Q(donor), zeros[1]]
        a = inertia_ratios(rates, poles)
        examples[str(donor)] = {
            "reservoir_to_crust": list(map(str, a)),
            "crust_fraction": str(1/(1+sum(a))),
            "donor_fraction": str(a[1]/(1+sum(a))),
        }
    # Unique critical point of the strictly convex G(-r), bracketed by bisection.
    lo, hi = 2., 5.
    for _ in range(52):
        r = (lo+hi)/2
        if sum(float(b)/(float(lam)-r)**2 for b,lam in zip(weights,poles)) < 0:
            lo = r
        else:
            hi = r
    r = (lo+hi)/2
    F = float(area)/sum(float(b)/(float(lam)-r) for b,lam in zip(weights,poles))
    crab_exponential_slope = 1.071e-6/(1.703*86400)
    print(json.dumps({"exact_checks":{"stars":star_count, "donor_traces":trace_count,
        "independent_signed_measurement_sets":test_from_measurements(rng),
        "distinct_donor_pairs":pair_count,"dimensions":[1,7]},
        "Crab_2017_published_fit_Hz_per_s":{
        "delayed_component_initial_slope":crab_exponential_slope,
        "net_initial_slope_with_tabulated_spindown_step":crab_exponential_slope-2.569e-12},
        "example":{"weights":list(map(str,weights)), "time_integral":str(area),
        "open_crust_fraction_interval":[str(2*area),str(5*area)],
        "models":examples, "max_donor_fraction":F,"maximizing_rate":r,
        "second_donor_weights":list(map(str,residues(list(map(Q,(3,8))),poles)))}},
        indent=2))


if __name__ == "__main__":
    main()
