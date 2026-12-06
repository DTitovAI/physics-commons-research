"""Exact constants in the localization estimates. No eigenvalue computation."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
import occupation

A = F(1, 72)
B = F(4, 25)
D = F(57, 31250)
G = F(63, 100)
H = F(9, 100)


def moves():
    # Flipping one singlet to a triplet can only add faces through that vertex.
    allowed = []
    for n, p in product(range(5), range(9)):
        d = A - D - n + B * p
        assert abs(d) <= 4
        allowed.append(d)
    # A transition has angular distance at most pi/L. Use pi^2 < 10.
    # On |x|<=L the wrong test has cost <= pi^2 L/108.
    assert 2 * 71**2 > 100**2
    loss = F(10, 108) * F(9, 2) + G * F(71, 100) * F(40, 81)
    assert loss < F(16, 25) and F(16, 25) ** 3 < D**3 * 6600**2
    return {
        "largest_delta_bound": 4,
        "loss_coefficient_upper": str(loss),
        "rounded_loss": "16/25",
        "mean_count_cutoff": 6600,
    }


def boundary(C, m, lower):
    ratio = 1 + (A - D) / C
    p0 = (ratio - 1) / (ratio**m - 1)
    assert 0 < p0 <= 1 and D - C * p0 > lower
    running = F(0)
    previous = F(0)
    for d in range(m + 1):
        nextp = p0 * ratio**d if d < m else F(0)
        guaranteed = D + (A - D) * running - C * max(previous, nextp)
        assert guaranteed >= D - C * p0
        previous = nextp
        running += nextp
    assert running == 1
    return {
        "boundary_cost": str(C),
        "maximum_radius": m - 1,
        "growth_ratio": str(ratio),
        "gap_rounded_down": str(lower),
        "gap_approximation": float(D - C * p0),
    }


def windows():
    theta = F(1, 1200)
    assert 1 - (1 - F(1, 2400)) ** 2 <= theta
    c = D - theta - F(1, 10000)
    assert c > 0 and c**3 * 19500**2 > F(16, 25) ** 3
    z = F(3, 2) * H / 150
    assert z == F(9, 10000) and (D - z) ** 3 * 19500**2 > F(16, 25) ** 3
    return dict(
        widths=[2400, 2400, 1200],
        mean_in_window=19500,
        strict_ratio="1/10000",
        slab_width=150,
        mean_per_layer=130,
    )


def checks():
    assert D / B == F(57, 5000)
    return dict(
        energy_weights=[str(A), str(D), str(B)],
        necessity=str(D / B),
        layers=boundary(H * F(3, 2), 25, F(1, 10000)),
        centres=boundary(H + 2 * G, 234, F(1, 10000)),
        coherence=moves(),
        windows=windows(),
        finite_switch=occupation.checks(A, D, B, G, H),
    )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Run with assertions enabled")
    print(json.dumps(checks(), indent=2))
