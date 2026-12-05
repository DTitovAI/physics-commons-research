"""Verify finite correlated-preprocessing witnesses and the Gaussian threshold.

All certification uses Arb balls. Eigensolvers supply candidate Gram factors only.
The independent direct tensor-product comparison uses NumPy on small blocks.
"""
import argparse
import json
from fractions import Fraction
from math import comb, isqrt

from flint import arb, arb_mat, ctx, fmpq


def real(value):
    value = Fraction(value)
    return arb(fmpq(value.numerator, value.denominator))


def gaussian(q, variance, mean=1):
    a = 1 - 2 * real(q)
    b2 = 1 - a*a
    variance, mean = real(variance), real(mean)
    v0 = 1 / (2*a)
    kappa2 = b2 / (2*a)
    v = v0 + kappa2 * variance
    root_factor = 1 + (1 - 1 / (4*v*v0)).sqrt()
    eve_noise = v * root_factor / (2*kappa2)
    excess = 1/b2 - a*a / (2*b2*(1 + (1 - a*a/(1 + b2*variance)).sqrt()))
    if not (eve_noise - variance - excess).contains(0):
        raise ArithmeticError("two formulas for the effective noise disagree")
    bob = (-mean*mean/(2*(variance + 1/(a*a)))).exp()
    eve = (-mean*mean/(2*eve_noise)).exp()
    return (eve - bob), (1 - a*a/4)/b2 - 1/(a*a)


def gaussian_examples():
    threshold = (2 - arb(3).sqrt()) / 2
    if not real("0.13397459621556") < threshold < real("0.13397459621557"):
        raise ArithmeticError("threshold enclosure")
    examples = {}
    for q, variance in [("0.132", 2), ("0.133", 7), ("0.1339", 100),
                        ("0.13397", 2000), ("0.13397459", 10**7)]:
        difference, limit = gaussian(q, variance)
        if not (difference > 0 and limit > 0):
            raise ArithmeticError("positive Gaussian margin missing at " + q)
        examples[q] = {"variance": variance, "affinity_margin": difference.str(14)}
    _, limit_above = gaussian("0.13397460", 10**7)
    if not limit_above < 0:
        raise ArithmeticError("limiting inequality should reverse above this threshold")
    return {"threshold": threshold.str(28), "limiting_channel_examples": examples}


def gram_sqrt_bound(matrix, fast, trace_residual=False):
    """Upper bound on the squared even-to-odd block norm of the positive square root."""
    size = matrix.nrows()
    if size == 1:
        return arb(0), arb(0)
    if fast:
        import numpy as np
        mid = np.array([[float(matrix[i, j].mid()) for j in range(size)] for i in range(size)])
        eigs, vectors = np.linalg.eigh(mid)
        candidates = ((arb(float(eigs[j])), [arb(float(x)) for x in vectors[:, j]])
                      for j in range(size))
    else:
        eigs, vectors = matrix.mid().eig(algorithm="approx", right=True)

        def columns():
            for j, eig in enumerate(eigs):
                v = [vectors[i, j].real.mid() for i in range(size)]
                w = [vectors[i, j].imag.mid() for i in range(size)]
                if sum(x*x for x in w) > sum(x*x for x in v):
                    v = w
                yield eig.real.mid(), v
        candidates = columns()

    raw, scaled = arb_mat(size, size), arb_mat(size, size)
    for j, (eig, column) in enumerate(candidates):
        norm2 = sum(x*x for x in column)
        if eig <= 0 or norm2 <= 0:
            continue
        factor = eig.sqrt() / norm2
        for i, x in enumerate(column):
            raw[i, j] = x
            scaled[i, j] = x * factor
    # The exact expression represented by the product is positive semidefinite.
    gram = scaled * raw.transpose()
    residual = gram*gram - matrix
    error = max(sum(abs(residual[i, j]).upper() for j in range(size)).upper()
                for i in range(size))
    observed = sum((gram[i, j]**2 for i in range(0, size, 2)
                    for j in range(1, size, 2)), arb(0)).abs_upper().sqrt()
    if trace_residual:
        # Decompose the residual into its matrix rows. Each has rank one
        # and trace norm equal to its Euclidean norm. Powers–Størmer bounds
        # the squared Hilbert–Schmidt error of the two positive square roots.
        row_norms = [sum((residual[i, j]**2 for j in range(size)), arb(0)).abs_upper().sqrt()
                     for i in range(size)]
        # The two off-diagonal parity blocks of a self-adjoint error have equal norm.
        root_error = (sum(row_norms, arb(0)) / 2).sqrt()
    else:
        root_error = (size*error).sqrt()
    return (observed + root_error)**2, error


def latent_lattice(mean, variance, step, radius, block_length):
    sites = [j*real(step) for j in range(-radius, radius + 1)]
    weights = [(-(s-real(mean))**2/(2*real(variance))).exp() for s in sites]
    total = sum(weights)
    return [s / isqrt(block_length) for s in sites], [w / total for w in weights]


def bob_deficit(m, a, biases, weights):
    # prob[j] is the mass of one specific output word of Hamming weight j.
    prob = [arb(0) for _ in range(m + 1)]
    for bias, weight in zip(biases, weights):
        p = (1 + a*bias)/2
        ratio = (1-p)/p
        term = weight*p**m
        for j in range(m + 1):
            prob[j] += term
            term *= ratio
    deficit = arb(0)
    for j in range((m + 1)//2):
        p, r = prob[j], prob[m-j]
        deficit += comb(m, j)*(p-r)**2/(p.sqrt() + r.sqrt())**2
    return deficit


def schur_block(degree, dim, moments, odds):
    binom_root = [real(comb(degree, i)).sqrt() for i in range(dim)]
    block = arb_mat(dim, dim)
    for i in range(dim):
        for j in range(i, dim):
            entry = sum((comb(i, h)*comb(degree-i, j-h)*moments[i+j-2*h]
                         for h in range(max(0, i+j-degree), i+1)), arb(0))
            entry *= odds[i+j] * binom_root[i] / binom_root[j]
            block[i, j] = block[j, i] = entry
    return block


def eve_deficit(m, q_frac, variance, biases, weights, cutoff, fast):
    q = real(q_frac)
    root_odds = (q/(1-q)).sqrt()
    odds = [root_odds**i for i in range(2*cutoff)]
    center = int(m*q_frac)
    reach = 4*isqrt(m) + int(4*variance) + 10
    lo, hi = max(0, center-reach), min(m//2, center+reach)
    shrink = [1-t*t for t in biases]
    sector_weights = [w*r**lo for w, r in zip(weights, shrink)]
    powers = [[t**i for i in range(2*cutoff)] for t in biases]
    trace, squared, residual = arb(0), arb(0), arb(0)
    for ell in range(lo, hi+1):
        degree = m-2*ell
        dim = min(cutoff, degree+1)
        moments = [sum((w*row[k] for w, row in zip(sector_weights, powers)), arb(0))
                   for k in range(2*dim-1)]
        sector_weights = [w*r for w, r in zip(sector_weights, shrink)]
        m0 = moments[0]
        multiplicity = comb(m, ell) - (comb(m, ell-1) if ell else 0)
        weight = multiplicity*q**ell*(1-q)**(m-ell)*m0
        block = schur_block(degree, dim, [z/m0 for z in moments], odds)
        trace += weight * block.trace()
        sqnorm, eps = gram_sqrt_bound(block, fast)
        if not sqnorm.is_finite():
            raise ArithmeticError(f"nonfinite root bound at sector {ell}")
        squared += weight * sqnorm
        if eps.upper() > residual:
            residual = eps.upper()
    leakage = (1-trace).upper()
    if leakage < 0:
        raise ArithmeticError("invalid omitted probability")
    return (4*(squared.sqrt() + (3*leakage).sqrt())**2).upper(), leakage, residual, [lo, hi]


def explicit_outer(bob_def, eve_def):
    # Increasing in C_E, decreasing with the Bob entropy upper bound. Endpoints
    # recorded below always make the logarithmic comparison conservative.
    c_e = (1-eve_def).lower()
    c_b = (1-bob_def).upper()
    if not 0 < c_b < c_e <= 1:
        return None
    n = 2
    while n <= 2**100:
        correction = (64*arb(1).exp()/9) * (1 + 4*(n*(1/c_e-1)).sqrt())
        # Ratio of the lower bound on H(U|E^n) to the upper bound on H(U|B^n).
        log_ratio = n*(c_e/c_b).log() + arb(2).log() - correction.log()
        log_ratio -= (1+arb(2).log()-n*c_b.log()).log()
        if log_ratio > 0:
            return {"even_outer_length": n, "log_entropy_ratio_lower": log_ratio.lower().str(15)}
        n *= 2
    raise ArithmeticError("outer length search exhausted")


def calculate(m, q, mean, variance, step, radius, cutoff, fast=False):
    if isqrt(m)**2 != m or not 0 < radius*step < isqrt(m):
        raise ValueError("the input must have an integer square root and biases strictly inside [-1,1]")
    if not (0 < q < Fraction(1, 2) and variance > 0 and step > 0 and mean > 0 and radius > 0 and cutoff > 0):
        raise ValueError("invalid witness")
    biases, weights = latent_lattice(mean, variance, step, radius, m)
    bob = bob_deficit(m, 1-2*real(q), biases, weights)
    eve, leakage, residual, sectors = eve_deficit(m, q, variance, biases, weights, cutoff, fast)
    gap = (bob-eve).lower()
    return {"first_block": m, "error_probability": str(q), "latent_mean": str(mean),
            "latent_variance": str(variance), "grid_spacing": str(step), "grid_radius_in_steps": radius,
            "dicke_cutoff": cutoff, "arb_bits": ctx.prec, "retained_sector_interval": sectors,
            "one_minus_bob_affinity": bob.str(18), "one_minus_eve_affinity_upper": eve.str(18),
            "affinity_advantage_lower": gap.str(18), "discarded_probability_upper": leakage.str(12),
            "max_unweighted_residual": residual.str(12), "strict_advantage_certified": bool(gap > 0),
            "finite_outer_witness": explicit_outer(bob, eve)}


def compare_dense():
    import numpy as np

    def product(matrix, n):
        result = np.array([[1.]])
        for _ in range(n):
            result = np.kron(result, matrix)
        return result

    count = 0
    for m in (4, 9):
        for q in (Fraction(1, 10), Fraction(133, 1000), Fraction(1, 5)):
            for mean in (Fraction(1, 4), Fraction(1, 2)):
                var, step, radius = Fraction(1), Fraction(1, 2), 3
                biases, weights = latent_lattice(mean, var, step, radius, m)
                p = float(q)
                a, off = 1-2*p, (p*(1-p))**.5
                eve = np.zeros((2**m, 2**m))
                bob = np.zeros(2**m)
                for t, w in zip(biases, weights):
                    t, w = float(t), float(w)
                    one = np.array([[1-p, t*off], [t*off, p]])
                    eve += w*product(one, m)
                    b = np.array([[(1+a*t)/2, (1-a*t)/2]])
                    bob += w*product(b, m).reshape(-1)
                vals, vec = np.linalg.eigh(eve)
                root = (vec*np.sqrt(np.maximum(vals, 0))) @ vec.T
                parity = np.array([(-1)**i.bit_count() for i in range(2**m)])
                dense_e = 1 - np.sum(root**2 * parity[:, None] * parity[None, :])
                dense_b = 1 - np.sum(np.sqrt(bob*bob[::-1]))
                arb_b = bob_deficit(m, 1-2*real(q), biases, weights)
                arb_e, _, _, _ = eve_deficit(m, q, var, biases, weights, m+1, False)
                if abs(dense_b - float(arb_b)) > 1e-11 or abs(dense_e - float(arb_e)) > 1e-11:
                    raise ArithmeticError(f"direct tensor-product mismatch for {(m, q, mean)}")
                count += 1
    return {"independent_tensor_product_comparisons": count, "each_compares": ["Bob", "Eve"]}


def compare_oscillator():
    """Independent Fock-basis sum for the thermal displacement overlap."""
    import math
    import numpy as np
    from scipy.special import eval_genlaguerre, gammaln

    worst = 0.
    count = 0
    for q in (0.10, 0.133, 0.14):
        a, b = 1-2*q, 2*math.sqrt(q*(1-q))
        v0, kappa = 1/(2*a), b/math.sqrt(2*a)
        for variance in (0., .4, 3., 12.):
            v = v0 + kappa*kappa*variance
            nu = math.sqrt(v*v0)
            ratio = (2*nu-1)/(2*nu+1)
            # The trace of the tail of the undisplaced thermal state is ratio**size.
            size = max(36, math.ceil(2*math.log(1e-14)/math.log(ratio)))
            n, m = np.indices((size, size))
            low, high = np.minimum(n, m), np.maximum(n, m)
            diff = high-low
            for mean in (.5, 2.):
                x = 2*kappa*kappa*mean*mean/math.sqrt(v/v0)
                probabilities = np.exp(-x + gammaln(low+1)-gammaln(high+1) + diff*math.log(x))
                probabilities *= eval_genlaguerre(low, diff, x)**2
                finite = float(np.sum((1-ratio)*ratio**((n+m)/2)*probabilities))
                trace = math.exp(-kappa**2*mean**2/(v*(1+math.sqrt(1-1/(4*nu**2)))))
                error = abs(finite-trace)
                if error > 2*ratio**(size/2) + 1e-12:
                    raise ArithmeticError('independent Fock-basis comparison')
                worst = max(worst, error)
                count += 1
    return {'independent_fock_sums': count, 'maximum_absolute_difference': worst}


def compare_gaussian_pairs():
    # Build each normalized density square root from finite oscillator unitaries.
    import math
    import numpy as np
    from scipy.linalg import expm

    size = 112
    annihilate = np.diag(np.sqrt(np.arange(1, size, dtype=float)), 1)
    create = annihilate.T
    shift = create-annihilate
    stretch = (create@create-annihilate@annihilate)/2
    count, worst = 0, 0.
    for q in (.13, .134, .145):
        a = 1-2*q
        b = 2*math.sqrt(q*(1-q))
        v0, kappa = 1/(2*a), b/math.sqrt(2*a)

        def make_root(mu, var):
            pos = v0+kappa*kappa*var
            nu = math.sqrt(pos*v0)
            ratio = (2*nu-1)/(2*nu+1)
            unit = expm(kappa*mu/math.sqrt(2)*shift) @ expm(.25*math.log(pos/v0)*stretch)
            weights = math.sqrt(1-ratio)*ratio**(np.arange(size)/2)
            d = 1+math.sqrt(1-1/(4*nu*nu))
            return (unit*weights)@unit.T, d*pos/(2*kappa*kappa), d*v0/2

        def classical(mean, x, y):
            return math.sqrt(2*math.sqrt(x*y)/(x+y))*math.exp(-mean**2/(4*(x+y)))

        for mu1, v1, mu2, v2 in [(0.,0.,.7,1.), (.4,.3,-1.2,3.), (1.,4.,1.,.1),
                                   (-1.3,2.,.2,5.), (.7,3.,-.7,3.)]:
            root1, pos1, mom1 = make_root(mu1,v1)
            root2, pos2, mom2 = make_root(mu2,v2)
            dense = float(np.sum(root1*root2))
            calculated = classical(mu1-mu2,pos1,pos2)*classical(0.,mom1,mom2)
            err = abs(dense-calculated)
            if err > 3e-11:
                raise ArithmeticError('unequal-covariance Gaussian overlap')
            if q >= (2-math.sqrt(3))/2 and calculated > classical(mu1-mu2,v1+a**-2,v2+a**-2)+1e-12:
                raise ArithmeticError('Gaussian family converse comparison')
            count += 1
            worst = max(worst,err)
    return {'independent_unequal_covariance_pairs': count, 'maximum_absolute_difference': worst}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--gaussian", action="store_true")
    mode.add_argument("--gaussian-pairs", action="store_true")
    mode.add_argument("--dense-test", action="store_true")
    mode.add_argument("--oscillator-test", action="store_true")
    mode.add_argument("--case", nargs=7, metavar=("M", "Q", "MEAN", "VAR", "STEP", "RADIUS", "CUTOFF"))
    parser.add_argument("--prec", type=int, default=224)
    parser.add_argument("--fast-eigen", action="store_true", help="Use NumPy for candidate eigenvectors only")
    args = parser.parse_args()
    ctx.prec = args.prec
    if args.gaussian:
        output = gaussian_examples()
    elif args.gaussian_pairs:
        output = compare_gaussian_pairs()
    elif args.dense_test:
        output = compare_dense()
    elif args.oscillator_test:
        output = compare_oscillator()
    else:
        m, q, mean, v, step, radius, cut = args.case
        output = calculate(int(m), Fraction(q), Fraction(mean), Fraction(v), Fraction(step),
                           int(radius), int(cut), args.fast_eigen)
    print(json.dumps(output, indent=2))
    if output.get("strict_advantage_certified") is False:
        raise SystemExit(1)
