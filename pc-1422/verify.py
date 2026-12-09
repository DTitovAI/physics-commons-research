"""Exact numerical certificate and optional independent finite-photon simulation."""
import argparse
from fractions import Fraction as F
from math import comb


def verify_moments():
    for n in (1, 4, 11, 31):
        for p in (F(1, 29), F(2, 5), F(1, 2), F(19, 23), F(1)):
            probabilities = [comb(n, k) * p**k * (1-p)**(n-k) for k in range(n+1)]
            mu = n*p
            v = mu*(1-p)
            assert sum(probabilities) == 1
            assert sum(w*(k-mu)**2 for k, w in enumerate(probabilities)) == v
            fourth = sum(w*(k-mu)**4 for k, w in enumerate(probabilities))
            assert fourth == 3*v*v + v*(1-6*p*(1-p))

    for m in (1, 3, 8, 25):
        r, delta = F(1, 33), F(-1, 500)
        gaussian_variance = F(1, m)
        # Condition on the exact number of pilot photons from the positive source.
        fourth = F(0)
        for k in range(m+1):
            shifted = delta + r*F(2*k-m, m)
            cond = shifted**4 + 6*shifted**2*gaussian_variance + 3*gaussian_variance**2
            fourth += F(comb(m, k), 2**m)*cond
        v = 1 + r*r
        assert fourth == 3*v*v/m**2 - 2*r**4/m**3 + 6*delta**2*v/m + delta**4
    print("Exact finite sums reproduce both fourth-moment identities.")


def certificate():
    m, n = 250000, 750000
    eta_min, d0, d1, offset = F(1, 2), F(1, 50), F(2, 25), F(1, 500)
    quantum = F(4, m+n)
    mu_min = n*eta_min*(d0**2/16)*(1-d0**2/32)
    assert mu_min > 9 and F(3, 9) + F(1, 81) < F(3, 5)**2
    noise = F(16, 25)*16/(n*eta_min)
    sqrt_noise_upper = F(523, 100000)
    assert noise < sqrt_noise_upper**2
    v = 1+d1**2/4
    fourth = 3*v**2/m**2 + 6*offset**2*v/m + offset**4
    h = d1**3/32
    upper = noise + h*h + 4*fourth/d0**2 + 2*h*sqrt_noise_upper
    assert upper < F(292, 10**7) < 10*quantum
    r = d1/2
    assert 2+6*r**2+r**4 < F(71, 50)**2
    assert m+n == 1000**2
    variation = F(1000, 16)*(d1**2-d0**2)*F(71, 50)
    lower = (d1-d0)**2*(1-variation)/4
    assert variation == F(213, 400)
    assert lower > F(420, 10**6) > 25*quantum
    assert lower > 14*upper
    for label, value in (("conditional count mean lower", mu_min),
                         ("sorter MSE upper", upper), ("direct MSE lower", lower),
                         ("worst-case bound ratio lower", lower/upper)):
        print(f"{label}: {value} (approximately {float(value):.11g})")


def simulate():
    import numpy as np
    rng = np.random.default_rng(1422)
    m, n, trials = 250000, 750000, 200000
    print(f"Sampling check only, {trials} trials per scene (uncertainties are one standard error)")
    for d in (0.02, 0.05, 0.08):
        for eta, delta in ((0.5, -0.002), (0.75, 0), (1.0, 0.002)):
            signs = rng.binomial(m, 0.5, size=trials)
            e = delta + rng.normal(0, m**-0.5, size=trials) + (d/2)*(2*signs/m-1)
            loss_adjusted = -eta*(np.expm1(-(e-d/2)**2/4)+np.expm1(-(e+d/2)**2/4))/2
            k = rng.binomial(n, loss_adjusted)
            loss = (4*np.sqrt(k/(n*eta))-d)**2
            print(f"d={d:.2f} eta={eta:.2f} offset={delta:+.3f}: "
                  f"MSE={loss.mean():.7g} +/- {loss.std(ddof=1)/trials**0.5:.2g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--simulate", action="store_true", help="also sample both stages (requires NumPy)")
    options = parser.parse_args()
    verify_moments()
    certificate()
    if options.simulate:
        simulate()
