"""Rigorous energy exclusions for unequal populations on two arbitrary latitudes.

All interval endpoints are integers in units 2^-44. Only math.isqrt is used.
"""

from functools import lru_cache
from math import isqrt


S = 1 << 44
LIMIT = 31 * S // 32


def ceil_div(n, d):
    return -((-n) // d)


def heptagon_root(left, right):
    """Isolate one root of t^3 - 7 t^2 + 14 t - 7 on the fixed grid."""

    def value(x):
        return ((x - 7 * S) * x + 14 * S * S) * x - 7 * S**3

    lo, hi = left * S, right * S
    sign = 1 if value(lo) > 0 else -1
    assert sign * value(lo) > 0 > sign * value(hi)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if sign * value(mid) > 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


def chord_types():
    """Each entry is (multiplicity, lower squared chord, upper squared chord)."""
    r2, r5 = isqrt(2 * S * S), isqrt(5 * S * S)
    return {
        0: [],
        1: [],
        2: [(1, 4 * S, 4 * S)],
        3: [(3, 3 * S, 3 * S)],
        4: [(4, 2 * S, 2 * S), (2, 4 * S, 4 * S)],
        5: [
            (5, (5 * S - r5 - 1) // 2, ceil_div(5 * S - r5, 2)),
            (5, (5 * S + r5) // 2, ceil_div(5 * S + r5 + 1, 2)),
        ],
        6: [(6, S, S), (6, 3 * S, 3 * S), (3, 4 * S, 4 * S)],
        7: [(7, *heptagon_root(a, b)) for a, b in ((0, 1), (2, 3), (3, 4))],
        8: [
            (8, 2 * S - r2 - 1, 2 * S - r2),
            (8, 2 * S, 2 * S),
            (8, 2 * S + r2, 2 * S + r2 + 1),
            (4, 4 * S, 4 * S),
        ],
    }


CHORDS = chord_types()


@lru_cache(maxsize=65536)
def polygon(m, q):
    """Enclose the regular polygon energy for (t + (4-t)q)^(-1/2)."""
    assert 0 <= q <= S
    lower = upper = 0
    for count, t_lo, t_hi in CHORDS[m]:
        d_lo = (t_lo * (S - q) + 4 * S * q) // S
        d_hi = ceil_div(t_hi * (S - q) + 4 * S * q, S)
        lower += count * isqrt(S**3 // d_hi)
        upper += count * (isqrt(S**3 // d_lo) + 1)
    return lower, upper


def angle_difference(x, y):
    """Enclose sin^2(arctan(x)-arctan(y)); x and y are fixed-grid points."""
    numerator = (x - y) ** 2 * S**3
    denominator = (S * S + x * x) * (S * S + y * y)
    return numerator // denominator, ceil_div(numerator, denominator)


def half_angle_range(first, second):
    a, b = first
    c, d = second
    outer = max(angle_difference(a, d)[1], angle_difference(b, c)[1])
    if b < c:
        inner = angle_difference(b, c)[0]
    elif d < a:
        inner = angle_difference(a, d)[0]
    else:
        inner = 0
    return inner, outer


def one_latitude(m, interval):
    """Pole and regular-polygon contributions grow with |tan(latitude/2)|."""
    a, b = interval
    u = max(a, -b, 0)
    denom = S * S - u * u
    pole_low = isqrt(2 * (S * S + u * u)) * S * S // denom
    ring_low = polygon(m, 0)[0] * (S * S + u * u) // denom
    return m * pole_low + ring_low


def lower_bound(k, first, second):
    l = 8 - k
    lo, hi = half_angle_range(first, second)
    return (
        S // 2
        + one_latitude(k, first)
        + one_latitude(l, second)
        + polygon(8, hi)[0]
        - polygon(k, lo)[1]
        - polygon(l, lo)[1]
    )


def certify(k, threshold_hundredths):
    # Reflect across the equator so that the first latitude is nonnegative.
    stack = [((0, LIMIT), (-LIMIT, LIMIT))]
    count = 0
    minimum = None
    while stack:
        first, second = stack.pop()
        lower = lower_bound(k, first, second)
        if 100 * lower > threshold_hundredths * S:
            minimum = lower if minimum is None else min(lower, minimum)
            count += 1
            continue
        if first[1] - first[0] >= second[1] - second[0]:
            a, b = first
            mid = (a + b) // 2
            assert a < mid < b
            stack.extend([((a, mid), second), ((mid, b), second)])
        else:
            a, b = second
            mid = (a + b) // 2
            assert a < mid < b
            stack.extend([(first, (a, mid)), (first, (mid, b))])
    return count, minimum


def verify():
    for m, entries in CHORDS.items():
        assert sum(row[0] for row in entries) == m * (m - 1) // 2
    single = S // 2 + one_latitude(8, (0, 0))
    assert 100 * single > 3425 * S
    print("0+8: E > 34.25")
    for k, bound in [(1, 3337), (2, 3292), (3, 3275)]:
        count, low = certify(k, bound)
        assert 100 * low > bound * S
        print(
            f"{k}+{8 - k}: E > {bound // 100}.{bound % 100:02}, {count} terminal rectangles"
        )


if __name__ == "__main__":
    verify()
