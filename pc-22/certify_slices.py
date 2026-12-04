"""Enclose the optimal plane sweepout at a=1/8, with exact orientation coverage.

Python 3.12, NumPy, SciPy (floating candidates only) and python-flint 0.9.0.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import json
import math
from pathlib import Path

from flint import arb, ctx

from slices import directions, optimal_multipliers

ctx.prec = 110
A = arb(1)/8
PI = arb.pi()
MAX_N = 131072
LOW = arb('0.9987014248')
HIGH = arb('0.9987014253')


@lru_cache(maxsize=None)
def angles(n):
    x,w = directions(n)
    cosines = [(arb(2*i)/n).cos_pi() for i in range(n//2+1)]
    z = PI/n
    return x,w,cosines,z*z.cot(),z/z.sin()


def discrete(theta, n, *, upper=False):
    float_x, weights, cosines, min_factor, max_factor = angles(n)
    tnum, candidates, _ = optimal_multipliers(0.125,float(theta.mid()),float_x,weights)
    t = arb(max(0.0,tnum))
    assert t >= 0 and t < 2*A/arb(3).sqrt()
    s, c = theta.sin(),theta.cos()
    multipliers = [arb(float(v)) for v in candidates]
    if upper:
        # This symbolic subtraction gives exactly zero discrete mean.
        mean = (2*sum(multipliers) - multipliers[0] - multipliers[-1])/n
        multipliers = [v-mean for v in multipliers]
    total = arb(0)
    for i,(co,lam) in enumerate(zip(cosines,multipliers)):
        assert abs(lam) < arb(1)/4
        u = 1+lam*lam
        base = u.sqrt()
        z = s*co+c*lam
        z2 = z*z
        cubic = A*z2*z/u
        val = base+cubic
        if not upper:
            resid = lam/base + 3*A*c*z2/u - 2*lam*cubic/u - t
            val = val-lam*t-3*resid*resid/4
        total += val if i in (0,n//2) else 2*val
    return total/(n*(min_factor if upper else max_factor))


def run():
    upper = discrete(arb('0.9506707158'),MAX_N,upper=True)
    assert upper < HIGH
    sizes = Counter()

    @lru_cache(maxsize=None)
    def lower(f):
        theta = PI*f.numerator/(2*f.denominator)
        x,w = directions(64)
        approx = optimal_multipliers(0.125,float(theta.mid()),x,w)[2]
        # The floating value chooses an effort level. Only ball comparisons certify.
        needed = math.sqrt(8/max(1e-12,approx-float(LOW.mid())))
        n = min(MAX_N,max(256,1 << max(0,math.ceil(math.log2(needed)))))
        while True:
            value = discrete(theta,n)
            if value > LOW or n == MAX_N:
                assert value > LOW
                sizes[n] += 1
                return value
            n *= 2

    stack = [(Fraction(0),Fraction(1))]
    leaves=0
    max_depth=0
    while stack:
        l,r=stack.pop()
        angle_width = (r-l)*Fraction(1,2)
        h = PI*angle_width.numerator/angle_width.denominator
        # f(theta)-theta^2/4 is concave, so the endpoint chord loses at most h^2/16.
        if lower(l).min(lower(r))-h*h/16 >= LOW:
            leaves += 1
            max_depth=max(max_depth,(r-l).denominator.bit_length()-1)
        else:
            mid=(l+r)/2
            assert mid.denominator <= 1 << 22
            stack.extend(((l,mid),(mid,r)))
    return dict(a='1/8',best_plane_width_over_2pi=['0.9987014248','0.9987014253'],
                upper_at_theta_radians='0.9506707158',verified_upper=str(upper),
                orientation_intervals=leaves,deepest_bisection=max_depth,
                sample_counts_by_angular_mesh=dict(sorted(sizes.items())))


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--save',type=Path)
    args=parser.parse_args()
    result=json.dumps(run(),indent=2)
    if args.save:
        args.save.write_text(result+'\n')
    print(result)
