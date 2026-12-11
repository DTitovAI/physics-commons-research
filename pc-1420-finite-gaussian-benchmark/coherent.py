"""Certify the optimum equal-energy coherent benchmark, including all collective receivers."""
from fractions import Fraction as F
from math import factorial
import json
from verify import SCALE, dyadic_entry, norm_certificate, outward, sqrt_ceil


def coherent_interval(cutoff=200):
    noise = F(4)
    alpha = F(1,8)
    mean_factor = 1/(1+noise)
    u, z, loss = noise*mean_factor, alpha*mean_factor, alpha**2*mean_factor
    # The alternating series brackets the scalar e^-loss.
    terms = [(-loss)**k/factorial(k) for k in range(11)]
    elo, ehi = sum(terms[:10]), sum(terms)
    assert 0 < elo < ehi
    scalar_uncertainty = (ehi-elo)/elo
    facts = [factorial(j) for j in range(cutoff+1)]
    previous = [z**j/facts[j] for j in range(cutoff+1)]
    matrix = [[0]*(cutoff+1) for _ in range(cutoff+1)]
    for i in range(cutoff+1):
        if i:
            row = [(z*previous[j]+(u*previous[j-1] if j else 0))/i for j in range(cutoff+1)]
        else:
            row = previous
        for j in range(i+1):
            val = mean_factor*elo*row[j]
            if i == j:
                val -= mean_factor*u**i/facts[i]
            matrix[i][j] = matrix[j][i] = dyadic_entry(val,facts[i]*facts[j])
        previous = row
    estimate, numerical = norm_certificate(matrix)
    advance = F(estimate,4*SCALE**3)
    err = (F(numerical,SCALE**3)+scalar_uncertainty)/4
    markov_s = F(123,100)
    denominator = 1-noise*(markov_s-1)
    exp_arg = alpha**2*(markov_s-1)/denominator
    assert 0 < exp_arg < 1
    t1 = 1/(denominator*(1-exp_arg)*markov_s**(cutoff+1))
    t0 = u**(cutoff+1)
    delta = (sqrt_ceil(t1)+sqrt_ceil(t0))/2
    lo,hi = F(1,2)-advance-err-delta,F(1,2)-advance+err
    assert F(48236,100000) < lo < hi
    return {"full_coherent_helstrom_error":[outward(lo,12),outward(hi,12,True)],
            "single_displaced_mode_cutoff":cutoff,"photon_tail_contribution_upper":outward(delta,12,True),
            "rounding_and_scalar_contribution_upper":outward(err,12,True)}


if __name__ == "__main__":
    print(json.dumps(coherent_interval(),indent=2))
