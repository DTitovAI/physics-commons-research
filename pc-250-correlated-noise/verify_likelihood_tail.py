"""Interval certificate with likelihood-ratio control of the compressed-state tail."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import comb, isqrt

from flint import arb, ctx

from verify import bob_deficit, explicit_outer, gram_sqrt_bound, latent_lattice, real, schur_block


def sector_range(job):
    m, q_frac, mean, variance, step, radius, cutoff, prec, lo, hi = job
    ctx.prec = prec
    q = real(q_frac)
    biases, prior = latent_lattice(mean, variance, step, radius, m)
    shrink = [1-bias*bias for bias in biases]
    weights = [w*h**lo for w,h in zip(prior, shrink)]
    root_odds = (q/(1-q)).sqrt()
    odds = [root_odds**i for i in range(2*cutoff)]
    powers = [[t**i for i in range(2*cutoff-1)] for t in biases]
    trace, squared = arb(0), arb(0)
    for ell in range(lo, hi+1):
        degree = m-2*ell
        dim = min(cutoff, degree+1)
        moments = [sum((w*row[k] for w,row in zip(weights, powers)), arb(0))
                   for k in range(2*dim-1)]
        weights = [w*h for w,h in zip(weights, shrink)]
        multiplicity = comb(m,ell) - (comb(m,ell-1) if ell else 0)
        weight = multiplicity * q**ell * (1-q)**(m-ell) * moments[0]
        block = schur_block(degree, dim, [v/moments[0] for v in moments], odds)
        trace += weight*block.trace()
        bound, _residual = gram_sqrt_bound(block, True, trace_residual=True)
        if not bound.is_finite():
            raise ArithmeticError(f"invalid square-root residual in sector {ell}")
        squared += weight*bound
    return trace.str(45), squared.str(45)


def finite(m, q, mean, variance, step, radius, cutoff, prec=224, workers=1):
    if (isqrt(m)**2 != m or not 0 < step*radius < isqrt(m) or not 0 < q < Fraction(1,2)
            or mean <= 0 or variance <= 0 or radius < 1 or cutoff < 1 or workers < 1):
        raise ValueError("invalid finite protocol")
    ctx.prec = prec
    center = int(m*q)
    reach = 4*isqrt(m) + int(4*variance) + 10
    lo, hi = max(0,center-reach), min(m//2,center+reach)
    # Fixed chunks make the intervals invariant to scheduling and worker count.
    jobs = [(m, q, mean, variance, step, radius, cutoff, prec, left, min(left+23,hi))
            for left in range(lo,hi+1,24)]
    if workers == 1:
        sums = list(map(sector_range, jobs))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            sums = list(pool.map(sector_range, jobs))
    retained = sum((arb(t) for t,_ in sums), arb(0))
    squared = sum((arb(z) for _,z in sums), arb(0))
    leakage = (1-retained).upper()
    sqrt_ratio = real(mean*radius*step/variance).exp()
    if not (0 <= leakage <= 1 and squared.is_finite()):
        raise ArithmeticError("invalid compression")
    eve = (4*squared + (sqrt_ratio+3)*leakage).upper()
    biases, weights = latent_lattice(mean, variance, step, radius, m)
    bob = bob_deficit(m,1-2*real(q),biases,weights)
    margin = (bob-eve).lower()
    return {
        "first_block":m, "error_probability":str(q), "latent_mean":str(mean),
        "latent_variance":str(variance), "grid_spacing":str(step),
        "grid_radius_in_steps":radius, "dicke_cutoff":cutoff, "precision_bits":prec,
        "retained_sectors":[lo,hi], "discarded_probability_upper":leakage.str(14),
        "compressed_deficit_upper":(4*squared).upper().str(18),
        "likelihood_factor_upper":sqrt_ratio.upper().str(14),
        "one_minus_eve_affinity_upper":eve.str(18),
        "one_minus_bob_affinity":bob.str(18), "affinity_advantage_lower":margin.str(18),
        "finite_outer_witness":explicit_outer(bob,eve), "strict_advantage_certified":bool(margin>0)
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("m", type=int)
    for name in ("q","mean","variance","step"):
        parser.add_argument(name,type=Fraction)
    parser.add_argument("radius",type=int)
    parser.add_argument("cutoff",type=int)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--prec",type=int,default=224)
    args=parser.parse_args()
    result=finite(args.m,args.q,args.mean,args.variance,args.step,args.radius,args.cutoff,args.prec,args.workers)
    print(json.dumps(result,indent=2))
    if not result["strict_advantage_certified"]:
        raise SystemExit(1)
