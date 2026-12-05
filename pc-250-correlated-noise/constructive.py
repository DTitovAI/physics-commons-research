"""Explicit qubit-to-oscillator error budget and finite BB84 block dimensions."""
import argparse
from fractions import Fraction
import json
from flint import arb, ctx, fmpq


def real(x):
    x = Fraction(x)
    return arb(fmpq(x.numerator, x.denominator))


def finite_lengths(q_value, mean_value, var_value):
    q, mu, v = map(real, (q_value, mean_value, var_value))
    if not (0 < q < real('0.5') and mu > 0 and v > 0):
        raise ValueError('invalid error or Gaussian parameters')
    a = 1-2*q
    b = 2*(q*(1-q)).sqrt()
    p = q/(1-q)
    v0 = 1/(2*a)
    kappa = b/(2*a).sqrt()
    V = v0+kappa*kappa*v
    variance_b = 1+a*a*v
    c_b = (-a*a*mu*mu/(2*variance_b)).exp()
    c_e = (-kappa*kappa*mu*mu/(V*(1+(1-1/(4*V*v0)).sqrt()))).exp()
    gap = (c_e-c_b).lower()
    if not gap > 0:
        raise ValueError('the two Gaussian affinities do not give a strict margin')
    T = 1
    while True:
        prior_tail = 2*(-(T-mu)**2/(2*v)).exp()
        if T > mu and 2*(2*prior_tail).sqrt() < gap/32:
            break
        T *= 2
    R = 1
    while True:
        obs_tail = 2*(-(R-a*mu)**2/(2*variance_b)).exp()
        if R > a*mu and obs_tail < gap/32:
            break
        R *= 2
    bins = 2
    while True:
        width = real(Fraction(2*R, bins))
        inflation = (a*mu*width/variance_b).exp()
        if (inflation-1)*c_b < gap/32:
            break
        bins *= 2
    thermal_mean = q/a
    max_amplitude = kappa*T/arb(2).sqrt()
    moments = [2**(2*i-1)*(factor*thermal_mean**i+max_amplitude**(2*i))
               for i, factor in [(1, 1), (2, 2), (3, 6)]]
    first = (1+moments[0]).sqrt()
    third = (1+7*moments[0]+6*moments[1]+moments[2]).sqrt()
    local = b*T/(2*a)
    power = 16
    while power < 20000:
        m = 1 << power
        inverse_root = 1/arb(m).sqrt()
        spectral = b*b*T*T/(4*a)*(2/(q*(1-q))).sqrt()*inverse_root
        angle = b**3*T**3/(3*a**3)*inverse_root
        thermal_tail = 2*p/(1-p)/(m*(1-b))  # b**m <= 1/[m*(1-b)]
        spin = 4*local/a.sqrt() * (2*(q*(1-q)).sqrt()/(1-p)*first*inverse_root+third/m)
        # Input grid and dyadic prior rounding each cost <= m**(-1/2) in L1.
        delta_e = spectral+angle+thermal_tail+spin+2*prior_tail+2*inverse_root
        c_e_low = (c_e-2*delta_e.sqrt()).lower()
        kolmogorov = 2*inverse_root + a*a*T*T/m
        l1_bins = 2*(bins+2)*kolmogorov + 2*prior_tail + 2*inverse_root
        c_b_high = (inflation*c_b + obs_tail + 2*l1_bins.sqrt()).upper()
        if T*inverse_root < real('0.5') and c_e_low > c_b_high and c_b_high < 1:
            break
        power += 8
    else:
        raise ArithmeticError('inner length search exhausted')

    n_power = 1
    while n_power < 20000:
        n = 1 << n_power
        inverse_prefactor = 64*arb(1).exp()/9 * (1 + 4*(n*(1/c_e_low-1)).sqrt())
        log_ratio = n*(c_e_low/c_b_high).log() + arb(2).log() - inverse_prefactor.log()
        log_ratio -= (1 + arb(2).log() - n*c_b_high.log()).log()
        if log_ratio > 0:
            break
        n_power += 1
    else:
        raise ArithmeticError('outer length search exhausted')
    sites = 2*T*m+1
    # Rounding every lattice mass downward, then adding the remaining mass to
    # the zero site, costs at most 2*sites*2**(-dyadic_bits) in L1.
    dyadic_bits = (2*sites).bit_length() + (power+1)//2
    return {'q': str(q_value), 'mu': str(mean_value), 'v': str(var_value),
            'latent_cutoff': T, 'latent_grid_step': '1/m', 'dyadic_probability_bits': dyadic_bits,
            'bob_observation_cutoff': R, 'number_of_interior_bins': str(bins),
            'log2_inner_length': power, 'log2_outer_length': n_power, 'log2_raw_bits_per_logical_bit': power+n_power,
            'gaussian_affinity_margin': gap.str(18), 'finite_eve_affinity_lower': c_e_low.str(18),
            'finite_bob_affinity_upper': c_b_high.str(18),
            'finite_affinity_margin_lower': (c_e_low-c_b_high).lower().str(18),
            'log_entropy_ratio_lower': log_ratio.lower().str(16)}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', nargs=3, metavar=('Q', 'MU', 'V'))
    args = parser.parse_args()
    ctx.prec = 256
    cases = [args.case] if args.case else [
        ('0.133', '4', '7'), ('0.1339', '15', '108'), ('0.13397', '60', '1777'),
        ('0.13397459', '4600', '10000000')]
    print(json.dumps([finite_lengths(*c) for c in cases], indent=2))
