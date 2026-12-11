"""Certified variational lower controls for the three largest backflow eigenvalues."""
from math import comb, factorial

from flint import arb


# Unnormalized amplitudes on the twelve consecutive momentum bins of width 1/4.
TRIALS = [
    [78650, 36366, 1436, -22071, -29302, -18393, 3467, 18435, 10764, -10120, -11280, 10400],
    [37978, -61976, -11954, 37604, 25402, -19350, -26995, 13699, 21466, -25276, 10972, -1882],
    [7398, -35381, 64630, -47664, -7561, 38394, -24157, -445, 9295, -6232, 2055, -315],
]


def spectral_controls():
    n = 28
    # Exact polynomial antiderivatives over [j/4,(j+1)/4], enclosed by Arb.
    moments = []
    for trial in TRIALS:
        row = []
        for degree in range(4 * n + 2):
            k = degree + 1
            numerator = sum(a * ((j + 1)**k - j**k) for j, a in enumerate(trial))
            row.append(arb(numerator) / (k * 4**k))
        moments.append(row)
    gram = [[arb(sum(a * b for a, b in zip(v, w))) / 4 for w in TRIALS] for v in TRIALS]
    norms_l1 = [arb(sum(abs(a) for a in w)) / 4 for w in TRIALS]
    error = 6 * arb(9)**(2 * n + 2) / (arb.pi() * factorial(2 * n + 3))
    matrix = [[arb(0) for _ in TRIALS] for _ in TRIALS]
    for i, v in enumerate(moments):
        for j in range(i + 1):
            w = moments[j]
            total = arb(0)
            for k in range(n + 1):
                term = arb(0)
                for h in range(2 * k + 1):
                    a, b = 4 * k - 2 * h, 2 * h
                    term += (-1)**h * comb(2 * k, h) * (v[a + 1] * w[b] + v[a] * w[b + 1])
                total += (-1)**k * term / factorial(2 * k + 1)
            value = -total / arb.pi() + arb(0, error * norms_l1[i] * norms_l1[j])
            matrix[i][j] = matrix[j][i] = value

    thresholds = ["0.0267", "0.000018", "0.0000000019"]
    for dim, threshold in enumerate(thresholds, 1):
        diff = [[matrix[i][j] - arb(threshold) * gram[i][j]
                 for j in range(dim)] for i in range(dim)]
        for k in range(dim):
            assert diff[k][k] > 0
            for i in range(k + 1, dim):
                for j in range(k + 1, dim):
                    diff[i][j] -= diff[i][k] * diff[k][j] / diff[k][k]
    # The cubic ramp in the analytic high-momentum estimate.
    a = arb(1) / 2
    integrated = sum(c * a**(2 - k) / ((k - 1) * (k - 2))
                     for c, k in [(36, 4), (48, 5), (16, 6)])
    assert integrated.contains(arb(344) / 5)
    eps = integrated.sqrt() / (200 * arb.pi())
    bound = eps * ((4 + eps * eps).sqrt() + eps) / 2
    assert bound < arb("0.01330")
    return {"sharp_interval_units": "m=hbar=1, time [-2,2]",
            "trial_momentum_support": [0, 3], "trial_dimension": 3,
            "sinc_taylor_order_in_y_squared": n, "uniform_kernel_error": str(error),
            "certified_eigenvalue_lower_bounds_in_descending_order": thresholds,
            "tail_upper_at_T_P_squared_over_m_hbar_100": str(bound)}
