"""Interval verification for the statements in proof.md. Requires python-flint."""
import json

from flint import arb, ctx
from spectral_check import spectral_controls


ctx.prec = 192
nu = arb(3).sqrt() / 4


def root_equation(z):
    return (arb(1) / 2 - nu - z) * z.bessel_k(nu) - z * z.bessel_k(1 - nu)


def kernel(x, y, z):
    return ((x / y).log() / 4).cosh() * (-z * abs(x - y)).exp()


def box_check():
    width = arb(1) / 10**6
    endpoints = [(1, 1), (5, 3), (11, 4), (14, 3), (31, 4), (13, 1), (43, 2), (36, 1)]
    weights = [100, -38, -26, -17, -11, -7, -4, -3]
    # Each ball encloses the entire closed box. Products include diagonal boxes.
    boxes = [arb(n) / d + arb(width / 2, width / 2) for n, d in endpoints]
    z = arb(27) / 1000
    enclosure = sum(
        a * b * kernel(x, y, z)
        for a, x in zip(weights, boxes)
        for b, y in zip(weights, boxes)
    )
    norm = sum(a * a for a in weights)
    assert norm == 12604 and arb("-7.5") < enclosure < arb("-7.1")
    return {"integral_divided_by_width_squared_before_normalization": str(enclosure),
            "normalized_kernel_expectation": str(width * enclosure / norm)}


def main():
    lower = "0.02795064597634911670"
    upper = "0.02795064597634911672"
    values = [root_equation(arb(bound)) for bound in (lower, upper)]
    assert values[0] > 0 and values[1] < 0
    band = arb(3) / (4 * arb(2).sqrt()) - arb(1) / 2
    assert arb("0.03033008588991064") < band < arb("0.03033008588991065")

    # An operator with spectrum in [-1,U], any single interval and a factor-two band.
    target = arb("0.03845")
    ceiling = arb("0.0725")
    outside = ((((1 + target) * (ceiling - band)).sqrt()
                - ((ceiling - target) * (1 + band)).sqrt()) / (1 + ceiling))**2
    assert arb("0.00041924") < outside < arb("0.00041925")
    print(json.dumps({"precision_bits": ctx.prec, "sharp_interval": spectral_controls(),
                      "z_star_bracket": [lower, upper],
                      "root_function_at_endpoints": [str(x) for x in values],
                      "negative_L2_state_at_z_0.027": box_check(),
                      "factor_two_total_negative_flux_upper_bound": str(band),
                      "minimum_outside_mass_at_flux_0.03845_with_U_0.0725": str(outside)},
                     indent=2))


if __name__ == "__main__":
    main()
