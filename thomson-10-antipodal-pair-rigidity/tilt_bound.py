"""Bound the energy cost of tilting an almost diametrical pair."""

import json
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory

from bernstein_input import arrays, lower_coefficients
from rings import Interval, interval, root


HERE = Path(__file__).resolve().parent
X_RANGE = (Q(".2205"), Q(".223"))
COS_RANGES = {
    "quarter": (Q("-.03"), Q(".03")),
    "half": (Q(-1), Q("-.999")),
    "eighth": (Q(".677"), Q(".738")),
    "three-eighths": (Q("-.738"), Q("-.677")),
}


def uniform_covers(data, program, python_replay=False):
    polynomial, den = arrays(data)
    with TemporaryDirectory() as tmp:
        for angle, cosine in COS_RANGES.items():
            y_range = (
                X_RANGE if angle in ("quarter", "half") else (-X_RANGE[1], -X_RANGE[0])
            )
            values = lower_coefficients(polynomial, den, (X_RANGE, y_range, cosine))
            assert all(abs(v) < 2**124 for v in values.flat)
            filename = Path(tmp) / (angle + ".txt")
            with filename.open("w") as out:
                print(*values.shape, file=out)
                for value in values.flat:
                    print(value, file=out)
            check = subprocess.run(
                [str(program), str(filename)],
                capture_output=True,
                text=True,
                check=True,
            )
            print(angle, check.stdout.strip())
            if python_replay:
                from replay_boxes import verify

                verify(filename)


def cap_force(s):
    """Enclose L(s), its derivative and its second Taylor coefficient."""
    r = root(1 - s)
    b = root(1 + r)
    a = 2 - r
    r2, r3 = r * r, r * r * r
    value = a * b / (2 * r2)
    dr = (-b / r2 + a / (2 * b * r2) - 2 * a * b / r3) / 2
    drr = (
        -1 / (b * r2)
        + 4 * b / r3
        - a / (4 * b * b * b * r2)
        - 2 * a / (b * r3)
        + 6 * a * b / (r3 * r)
    ) / 2
    return value, -dr / (2 * r), (drr / r2 - dr / r3) / 8


def magnitude(x):
    return max(abs(x.lo), abs(x.hi))


def fp(t):
    d = interval(2 - 2 * t)
    return 1 / (d * root(d))


def fpp(t):
    d = interval(2 - 2 * t)
    return 3 / (d * d * root(d))


def constants(data, baseline, upper):
    lower = Q(1, 520000)
    u = upper
    h, m, g = (Q(data[key]) for key in ("h", "m", "g"))
    assert all(Q(data[key]) == Q(baseline[key]) for key in ("h", "g", "m"))
    assert Q(data["eta"]) == 0 and Q(baseline["eta"]) == Q(".01")
    eta = Q(baseline["eta"])
    contraction = 1 / (1 + root(1 - u * u).lo)
    e_over_u_squared = 2 * contraction
    offset_over_u_squared = Q(3, 10**21) / lower**2
    # Taylor comparison of the projected energy with the unrestricted minimum.
    e_max = root(e_over_u_squared).hi * u
    curvature = Q(9, 2) / Q(".90") + 20 / (Q(".90") - 2 * e_max) ** 3
    delta = Q("33.001")
    assert curvature * e_over_u_squared + offset_over_u_squared < delta
    assert Q(".59") + 2 * e_max + e_max**2 < Q(".60")
    height_error = root(delta / (7 * eta)).hi * u
    s = Interval(h * h - height_error, h * h + height_error)
    z = root(s)
    assert z.lo > Q(".42") and z.hi < Q(".43")
    xlo, xhi = X_RANGE
    assert 2 * xlo / (1 + xlo * xlo) < z.lo <= z.hi < 2 * xhi / (1 + xhi * xhi)
    angle = Q(22, 56) * root(128 * delta / eta).hi * u
    assert 1 - 2 * angle * angle > Q(".9")
    assert Q("1.9") * Q(".9") ** 2 * (Q(".9") ** 2 - Q(".5")) ** 2 > delta * u * u / eta
    diagonal = root(Q(1, 2))
    assert diagonal.lo - 2 * angle > Q(".67") and Q(".42") ** 2 + Q(".9") ** 2 * Q(
        ".67"
    ) > Q(".60")
    assert 2 * angle < COS_RANGES["quarter"][1]
    assert -1 + 2 * angle**2 < COS_RANGES["half"][1]
    assert COS_RANGES["eighth"][0] < diagonal.lo - 2 * angle
    assert diagonal.hi + 2 * angle < COS_RANGES["eighth"][1]
    assert COS_RANGES["three-eighths"][0] < -diagonal.hi - 2 * angle
    assert -diagonal.lo + 2 * angle < COS_RANGES["three-eighths"][1]

    # The optimum anchor bounds the angular-error norm by half the coarser bound.
    phase_norm = Q(22, 56) * root(32 * delta / eta).hi * u
    cosine_squares = 4 - root(8).hi * phase_norm
    b0, b1 = map(Q, data["cosine_coefficients"])
    force, slope, _ = cap_force(interval(h * h))
    at_origin = magnitude(force - b0 - b1 * (2 * h * h / (m * m) - 1))
    slope_error = magnitude(slope - 2 * b1 / (m * m))
    quadratic = magnitude(cap_force(s)[2])
    interpolation = (
        8 * at_origin / lower
        + slope_error * root(8 * delta / (7 * eta)).hi
        + quadratic * delta * u / (7 * eta)
    )
    gram = [[Q(v) for v in row] for row in data["grams"][2]]
    a, b, c = gram[0][0], gram[0][1], gram[1][1]
    square_cost = (c * b0 * b0 - 2 * b * b0 * b1 + a * b1 * b1) / (2 * (a * c - b * b))
    assert a > 0 and a * c > b * b
    # Uniform Taylor lower bounds in the two cap interactions.
    shift = u + contraction * u * u
    plus = fpp(z.lo - shift).lo
    minus = fpp(-z.hi - shift).lo
    radial = z.hi * (fp(z.hi).hi - fp(-z.hi).lo)
    gain = Q(1, 4) - 8 * contraction * radial
    gain += (1 - s.hi) * (plus + minus) * cosine_squares / 2
    gain -= 8 * contraction * u * z.hi * (plus + minus)
    advantage = gain - square_cost - interpolation - offset_over_u_squared
    print(
        f"u <= {u}, cap gain > {float(gain):.8f}, first harmonic cost "
        f"< {float(square_cost):.8f}, interpolation cost < {float(interpolation):.8f}."
    )
    print(
        f"Energy advantage over the candidate, per u squared, exceeds {float(advantage):.8f}."
    )
    assert advantage > Q(1, 100)


if __name__ == "__main__":
    data = json.loads((HERE / "tilted-kernel.json").read_text())
    baseline = json.loads((HERE / "axial-kernel.json").read_text())
    constants(data, baseline, Q(1, 20000))
    if len(sys.argv) > 1:
        if sys.argv[2:] not in ([], ["--python-replay"]):
            raise SystemExit(
                "Usage: tilt_bound.py [compiled-subdivide [--python-replay]]"
            )
        uniform_covers(data, Path(sys.argv[1]).resolve(), bool(sys.argv[2:]))
