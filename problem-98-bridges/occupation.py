"""Finite rational certificate for simultaneous occupation, at the physical couplings.
The only input is a short list of rational half-angle tangents.
"""

from fractions import Fraction as F
from pathlib import Path
from itertools import product
import json

ROOT = Path(__file__).resolve().parent


def checks(a, d, b, g, h):
    v = json.loads((ROOT / "switch.json").read_bytes())
    lo, hi = v["first"], v["last"]
    nums = v["tangent_half_angle"]
    den = v["unit"]
    assert (lo, hi, den) == (-64, 56, 10**6) and len(nums) == hi - lo + 1
    assert (nums[0], nums[-1]) == (0, den)
    assert all(type(k) == int and 0 <= k <= den for k in nums)
    delta = F(1822, 10**6)
    assert 0 < delta < d < a

    def rotation(x):
        t = F(nums[min(hi, max(lo, x)) - lo], den)
        c, s = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
        assert c * c + s * s == 1 and min(c, s) >= 0
        return c, s, d - delta + (a - d) * s * s

    rot = {x: rotation(x) for x in range(lo - 16, hi + 17)}
    for np, nw in product(range(5), range(9)):
        step = nw - 2 * np
        assert abs(step) <= 8 and max(step, 0) <= nw and max(-step, 0) <= 2 * np
    vals = {}
    for y in range(lo - 8, hi + 9):
        c, s, _ = rot[y]

        def slope(direction):
            m = F(0)
            for k in range(1, 9):
                u, v, q = rot[y - direction * k]
                assert q > 0
                m = max(m, (1 - c * u - s * v) ** 2 / (k * q))
            return m

        plus, minus = slope(1), slope(-1)
        pw = s * s + 16 * g * g * minus
        ww = b * c * c + 8 * g * g * plus
        # P=U+(-y)_+/2, W=2U+(y)_+.
        const = F(max(-y, 0), 2) * pw + max(y, 0) * ww
        cost = pw + 2 * ww
        assert const <= F(929, 1000) and cost <= F(51, 50), (
            y,
            float(const),
            float(cost),
        )
        vals[y] = (const, cost)
    assert rot[lo][:2] == (1, 0) and rot[hi][:2] == (0, 1)
    # For y beyond either end by >=8 both slopes vanish.
    assert max(1, 2 * b) <= F(51, 50)
    assert delta * 510 > F(929, 1000)
    assert (delta - F(1, 1200) - F(51, 50) * F(1, 10000)) * 1050 > F(929, 1000)
    assert (delta - F(3, 2) * h / 150) * (150 * 7) > F(929, 1000)
    return dict(
        delta=str(delta),
        constant="929/1000",
        joint_penalty="51/50",
        positions=len(vals),
        comparisons=16 * len(vals),
        peak_constant_at=max(vals, key=lambda y: vals[y][0]),
        peak_penalty_at=max(vals, key=lambda y: vals[y][1]),
        mean_count=510,
        window_mean=1050,
        slab_mean_per_layer=7,
    )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    from locality import A, D, B, G, H

    print(checks(A, D, B, G, H))
