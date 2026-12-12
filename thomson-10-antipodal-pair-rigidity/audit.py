"""Audit the polynomial identity, sharpness bridge and geometric constants."""

import json
from fractions import Fraction as Q
from pathlib import Path

from bernstein_input import arrays, pole_minorant
from rings import critical_radius, interval, root, ten


def cheb_values(x, degree):
    vals = [Q(1), x]
    while len(vals) <= degree:
        vals.append(2 * x * vals[-1] - vals[-2])
    return vals


def pair_kernel(z, w, c, data):
    """Evaluate the supplied Gram forms directly, without coefficient expansion."""
    h, scale = Q(data["h"]), Q(data["m"])
    tz = cheb_values(z / scale, data["D"])
    tw = cheb_values(w / scale, data["D"])
    tc = cheb_values(c, data["K"])
    matrices = iter(data["grams"])
    result = Q(0)
    for k in range(data["K"] + 1):
        for parity in (0, 1):
            vanish = (k, parity) in ((0, 0), (4, 1))
            indices = list(range(parity, data["D"] + 1 - 2 * vanish, 2))
            block = next(matrices)
            assert len(indices) == len(block) and indices
            weight = tc[k]
            if vanish:
                weight *= (z * z - h * h) * (w * w - h * h) / scale**4
            for i, row in zip(indices, block):
                result += (
                    weight * tz[i] * sum(Q(b) * tw[j] for j, b in zip(indices, row))
                )
    assert next(matrices, None) is None
    return result


def evaluate_tensor(a, x, y, c):
    def horner(values, point):
        result = Q(0)
        for value in reversed(values):
            result = result * point + value
        return result

    return horner([horner([horner(row, c) for row in plane], y) for plane in a], x)


def compare_polynomial(data):
    polynomial, common_denominator = arrays(data)
    pole = pole_minorant(Q(data["h"]))
    h, g, eta = (Q(data[k]) for k in ("h", "g", "eta"))

    def latitude(x):
        return 2 * x / (1 + x * x), (1 - x * x) / (1 + x * x)

    def pole_lower(x):
        return sum(v * x ** (2 * i) for i, v in enumerate(pole)) / (1 - x * x)

    def den(x):
        return (1 + x * x) ** 6 * (1 - x * x)

    samples = [
        (Q(0), Q(0), Q(0)),
        (Q(1, 3), -Q(1, 3), Q(-1)),
        (Q(1, 3), Q(1, 3), Q(1)),
        (Q(2, 9), -Q(5, 23), Q(3, 4)),
        (Q(7, 31), Q(4, 19), Q(-1, 9)),
        (Q(1, 13), -Q(1, 11), Q(-7, 8)),
        (Q(3, 17), Q(0), Q(1)),
        (Q(0), Q(4, 21), Q(-1, 2)),
    ]
    for x, y, c in samples:
        z, r = latitude(x)
        w, s = latitude(y)
        t = z * w + r * s * c
        b = (1 + c) * c * c * (c * c - Q(1, 2)) ** 2
        k = (
            g
            + eta * ((z * z - h * h) ** 2 + (w * w - h * h) ** 2 + b)
            + pair_kernel(z, w, c, data)
            + (pair_kernel(z, z, 1, data) + pair_kernel(w, w, 1, data)) / 14
            - (pole_lower(x) + pole_lower(y)) / 7
        )
        direct = (
            (1 + x * x)
            * (1 + y * y)
            * (den(x) * den(y)) ** 2
            * (1 - 2 * (1 - t) * k * k)
        )
        assert direct == evaluate_tensor(polynomial, x, y, c) / common_denominator
    print(
        f"Polynomial identity also evaluated directly at {len(samples)} rational triples."
    )


def check_constants(data):
    h, g, eta = (Q(data[k]) for k in ("h", "g", "eta"))
    # A feasible point, without dependency loss from a finite-width minimizer interval.
    radius = root(1 - h * h).lo
    energy_upper = ten(interval(radius))[0].hi
    offset = energy_upper - Q(1, 2) - 28 * g
    assert 0 < offset < Q(3, 10**21)
    v = critical_radius(ten)
    true_h = root(1 - v * v)
    height_rounding = max(abs(h - true_h.lo), abs(h - true_h.hi))
    assert height_rounding < Q(1, 10**14)
    assert Q(42, 100) < true_h.lo < true_h.hi < Q(43, 100)
    assert energy_upper < Q("32.716949460148")

    # For an exact antipode use delta=offset. The larger cutoff below also
    # covers projection from an arbitrary minimizer with almost opposite caps.
    displacement = Q(2, 10**6)
    u = Q(1, 520000)
    assert u * u * 2 / (1 + root(1 - u * u).lo) < displacement**2
    # The older unrestricted bound M<=0.59 already puts all distances above 0.90.
    separation = Q(9, 10)
    remainder = Q(9, 2) / separation + 20 / (separation - 2 * displacement) ** 3
    assert remainder < 33
    for tag, delta in [
        ("antipodal", offset),
        ("near-antipodal", offset + 33 * displacement**2),
    ]:
        a = root(delta / (7 * eta)).hi
        abs_z_lo = root(h * h - a).lo
        dz = a / (h + abs_z_lo) + height_rounding
        # |angle - j*pi/4| <= pi*sqrt(128 B)/8.
        dphi = Q(22, 7) * root(128 * delta / eta).hi / 8
        # The shortest latitude arc has length at most (5/4)*dz in this band.
        assert h - dz > Q(".42") and h + dz < Q(".43")
        assert (1 - Q(".43") ** 2) * Q(5, 4) ** 2 > 1
        assert 1 - 2 * dphi**2 > Q(".9")
        assert (1 + Q(".9")) * Q(".9") ** 2 * (
            Q(".9") ** 2 - Q(".5")
        ) ** 2 > delta / eta
        assert root(Q(1, 2)).lo - 2 * dphi > Q(".70")
        assert Q(".42") ** 2 + Q(".90") ** 2 * Q(".70") > Q(".60")
        err = Q(5, 4) * dz + dphi
        if tag == "near-antipodal":
            err += displacement
        print(
            f"{tag}: height error < {float(dz):.6g}, azimuth error < {float(dphi):.6g}, "
            f"maximum chord error < {float(err):.6g}"
        )
        # Choose the vertex whose summed angular defect is smallest. Its row
        # receives at most 2/8 of the total angular budget. Euclidean norms
        # below are over all ten labelled points and their three components.
        height_norm = a / (h + abs_z_lo) + root(8).hi * height_rounding
        angle_norm = Q(22, 7) * root(32 * delta / eta).hi / 8
        chord_norm = Q(5, 4) * height_norm + angle_norm
        if tag == "near-antipodal":
            chord_norm += root(2).hi * displacement
        assert chord_norm < Q(1, 3000)
        print(
            f"{tag}: Euclidean norm of the ten chord displacements < {float(chord_norm):.7g}"
        )
    print("Feasible energy minus rational lower certificate is below 3e-21.")


if __name__ == "__main__":
    data = json.loads((Path(__file__).parent / "axial-kernel.json").read_text())
    check_constants(data)
    print("Axial kernel")
    compare_polynomial(data)
    print("Tilted kernel")
    compare_polynomial(
        json.loads((Path(__file__).parent / "tilted-kernel.json").read_text())
    )
