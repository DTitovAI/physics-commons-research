"""Exact coupling continuation and occupation-parity interpolation."""
import argparse
import json
from fractions import Fraction as F
from pathlib import Path
from math import isqrt


def evaluate(record, proof):
    g, h = F(record['g']), F(record['h'])
    kappa = F(record['endpoint_gap'])
    target = F(63, 100)
    assert all(F(v) == 1 for v in record['dimer_type_weights'].values())
    assert F(proof['g']) == g and h == F(9, 100)
    assert 0 < kappa < 1 + h
    # W <= D for the interlayer exchange, by adding the two spin-one vectors.
    endpoint = g * (1 + h) / (1 + h - kappa)
    assert (endpoint/g) * kappa - (endpoint/g-1) * (1+h) == 0
    # At the target planar coupling only the number-changing part is scaled.
    # The spin-one star gives D + k V_diag + l W >= (1-5k/4-l) D
    # provided k/2 >= l >= 0. Apply after subtracting s H(g).
    m = 1 - h - F(5, 4) * target
    s = m / (1 - h - F(5, 4) * g - kappa)
    hopping_fraction = s*g/target
    assert 0 < s < 1 and (target-s*g)/2 >= (1-s)*h
    assert s*kappa + (1-s)*(1-h) - F(5,4)*(target-s*g) == 0
    # Round sqrt(1/2) upward on a decimal rational grid to bound c3 from below.
    grid=10**12
    cosine_upper=F(isqrt(grid*grid//2)+1,grid)
    assert 2*cosine_upper**2>1
    slope=1-h-F(5,4)*g-kappa
    band_lower=m-target*cosine_upper*slope/g
    # If a minority of at most 15% contributed, r^2 would be <= 4*.15*.85.
    assert hopping_fraction**2 > 4*F(3,20)*F(17,20) or g < F(599,1000)
    return dict(base=str(g), h=str(h), kappa=str(kappa),
                full_endpoint=str(endpoint), full_decimal=float(endpoint),
                target=str(target), parity_coherence_fraction=str(hopping_fraction),
                fraction_decimal=float(hopping_fraction),three_sector_energy_lower=str(band_lower),
                three_sector_energy_lower_decimal=float(band_lower))


if __name__ == '__main__':
    p=argparse.ArgumentParser()
    p.add_argument('gap',type=Path);p.add_argument('proof',type=Path)
    a=p.parse_args()
    print(json.dumps(evaluate(json.loads(a.gap.read_text()),json.loads(a.proof.read_text())),indent=2))
