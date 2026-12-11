"""Exact controls for the two prior endpoints and numerical reference-input checks."""
from fractions import Fraction as F
import json
import math

import numpy as np


def kraus_pairs(a):
    e = np.eye(9, dtype=int).reshape(9, 3, 3)
    d = (np.diag([0, 1, a]), np.diag([1, 0, a]))
    l = (a * e[5] - e[7], -a * e[2] + e[6])
    return d, l


def gram(left, right):
    return sum(k.conj().T @ h for k, h in zip(left, right))


def skew_weight(blocks, bath=1):
    return sum(np.sum(abs((k - k.T) / F(2)) ** 2) for k in blocks) / (3 * bath)


def reduce_polynomial_at_a(fn):
    """Return the exact constant and linear terms modulo a^2=1/2 for degree <=2."""
    zero, plus, minus = (fn(F(x)) for x in (0, 1, -1))
    return zero + (plus + minus - 2 * zero) / F(4), (plus - minus) / F(2)


def one_bit_exact():
    target = np.eye(3, dtype=int)
    for selector in (0, 1):
        def residual(x):
            blocks = kraus_pairs(x)[selector]
            return gram(blocks, blocks) - target
        assert all(np.all(v == 0) for v in reduce_polynomial_at_a(residual))

    def cross(x):
        d, l = kraus_pairs(x)
        k = gram(d, l)
        return k + k.T

    assert all(np.all(v == 0) for v in reduce_polynomial_at_a(cross))
    assert reduce_polynomial_at_a(lambda x: skew_weight(kraus_pairs(x)[1])) == (F(1, 2), F(2, 3))


def zero_bit_exact():
    swap = np.eye(9, dtype=int).reshape(3, 3, 3, 3).transpose(1, 0, 2, 3).reshape(9, 9)
    bell = np.eye(3, dtype=int).reshape(9)
    unitary = swap - F(2, 3) * np.outer(bell, bell)
    assert np.array_equal(unitary @ unitary.T, np.eye(9, dtype=int))
    tensors = unitary.reshape(3, 3, 3, 3)
    blocks = [tensors[:, i, :, j] for i in range(3) for j in range(3)]
    assert skew_weight(blocks, bath=3) == F(25, 27)


def werner_kraus(t):
    units = np.eye(9).reshape(3, 3, 3, 3)
    plus = [units[i, i] / math.sqrt(2) for i in range(3)]
    plus += [(units[i, j] + units[j, i]) / 2 for i in range(3) for j in range(i + 1, 3)]
    minus = [(units[i, j] - units[j, i]) / math.sqrt(2) for i in range(3) for j in range(i + 1, 3)]
    return [math.sqrt(1-t)*k for k in plus] + [math.sqrt(t)*k for k in minus]


def output_factor(psi, blocks):
    return np.column_stack([(psi @ k.T).ravel() for k in blocks])


def optimal_error(t, cap):
    return max(0., math.sqrt(t*(1-cap)) - math.sqrt((1-t)*cap))


def enclosed_sqrt(x):
    scale = 10**15
    num = math.isqrt(x.numerator * scale**2 // x.denominator)
    return F(num, scale), F(num+1, scale)


def exact_tolerance_decisions():
    t = F(99, 100)
    cap0 = F(25, 27)
    low, high = enclosed_sqrt(F(2))
    limits = [(cap0, cap0), ((3+2*low)/6, (3+2*high)/6)]
    for (lo, hi), (wanted_low, wanted_high) in zip(limits, [(F(17,100),F(18,100)), (F(6,100),F(7,100))]):
        assert hi < t
        lower = enclosed_sqrt(t*(1-hi))[0] - enclosed_sqrt((1-t)*hi)[1]
        upper = enclosed_sqrt(t*(1-lo))[1] - enclosed_sqrt((1-t)*lo)[0]
        assert wanted_low < lower <= upper < wanted_high


def main():
    zero_bit_exact()
    one_bit_exact()
    exact_tolerance_decisions()
    cap = (3 + 2*math.sqrt(2)) / 6
    d, l = kraus_pairs(1/math.sqrt(2))
    for z in np.linspace(0, 1, 31):
        blocks = [math.sqrt(1-z)*a + math.sqrt(z)*b for a, b in zip(d, l)]
        assert np.allclose(gram(blocks, blocks), np.eye(3), atol=1e-13, rtol=0)
        s = sum(np.linalg.norm((k-k.T)/2)**2 for k in blocks) / 3
        assert abs(s-z*cap) < 1e-13

    rng = np.random.default_rng(6847)
    tests = 0
    bell = np.eye(3) / math.sqrt(3)
    for t in [0., .125, .5, 25/27, .96, cap, .99, 1.]:
        for s in [0., .25, 25/27, cap, 1.]:
            expected = math.sqrt(t*s) + math.sqrt((1-t)*(1-s))
            for j in range(13):
                if j == 0:
                    psi = bell
                else:
                    shape = (1 + j % 5, 3)
                    psi = rng.normal(size=shape) + 1j*rng.normal(size=shape)
                    psi /= np.linalg.norm(psi)
                x = output_factor(psi, werner_kraus(t))
                y = output_factor(psi, werner_kraus(s))
                fid = np.linalg.svd(x.conj().T @ y, compute_uv=False).sum()
                assert fid >= expected - 2e-13
                if j == 0:
                    assert abs(fid-expected) < 2e-13
                tests += 1
    example = [optimal_error(.99, c) for c in (25/27, cap, 1.)]
    assert .17 < example[0] < .18 and .06 < example[1] < .07 and example[2] == 0
    print(json.dumps({"exact_zero_bit_sector": "25/27", "exact_one_bit_sector": "1/2+sqrt(2)/3",
                      "one_bit_interpolating_isometry": "exact quadratic coefficients passed",
                      "work_bits_at_errors_0.06_0.07_0.18_for_t_0.99_certified":[2, 1, 0],
                      "interpolation_controls": 31, "reference_input_checks": tests,
                      "errors_at_t_0.99_for_0_1_2_bits": [round(v, 12) for v in example]}, indent=2))


if __name__ == "__main__":
    main()
