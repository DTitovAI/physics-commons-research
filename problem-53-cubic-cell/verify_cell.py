"""Certify four population bounds on the cubic five-torus using only integers."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import factorial, isqrt, prod

SCALE = 10**8
OFFSETS = tuple(product((0, 1), repeat=5))
# Population, 1000 times squared distance, three coefficients and tolerance.
# Coefficients and tolerance are also expressed in thousandths.
CASES = (
    (17, 1950, 1000, 700, 300, 60),
    (18, 1900, 1134, 776, 309, 26),
    (19, 1860, 1220, 828, 319, 22),
    (20, 1827, 1312, 887, 331, 12),
)


@cache
def cosine(level, k):
    """Return integer endpoints enclosing SCALE*cos(pi*k/2**level)."""
    n = 1 << level
    if k == 0:
        return SCALE, SCALE
    if k == n:
        return -SCALE, -SCALE
    if 2 * k == n:
        return 0, 0
    if 2 * k > n:
        lo, hi = cosine(level, n - k)
        return -hi, -lo
    if k % 2 == 0:
        return cosine(level - 1, k // 2)
    lo, hi = cosine(level - 1, k)
    # Positive half-angle root. Round the lower endpoint down and the upper up.
    lower = isqrt((SCALE + lo) * SCALE // 2)
    upper = isqrt((SCALE + hi) * SCALE // 2) + 1
    return lower, min(upper, SCALE)


@cache
def small_at_vertex(level, vertex, a, b, c, eps):
    bounds = [cosine(level, k) for k in vertex]
    e1 = e2 = e3 = 0
    for lo, _ in bounds:
        e3 += e2 * lo
        e2 += e1 * lo
        e1 += lo
    # The integers e1,e2,e3 use scaled cosines. Bound the error of 1000*F
    # by the sum of coordinate widths times the derivative bound a+4b+6c.
    value = 1000 * SCALE**3 + a * e1 * SCALE**2 + b * e2 * SCALE + c * e3
    error = (a + 4 * b + 6 * c) * SCALE**2 * sum(hi - lo for lo, hi in bounds)
    return value + error <= eps * SCALE**3


def verify(radius_squared_milli, a, b, c, eps):
    boxes = {(0,) * 5}
    counts = []
    covered = Fraction()
    for level in range(15):
        n = 1 << level
        radial = kernel = split = 0
        children = set()
        for box in boxes:
            if 1000 * sum((k + 1) ** 2 for k in box) < radius_squared_milli * n**2:
                radial += 1
            # Cosine runs monotonically between its endpoint values. F is affine
            # in each cosine separately, hence its maximum occurs at a vertex.
            elif all(
                small_at_vertex(
                    level, tuple(sorted(k + v for k, v in zip(box, bits))), a, b, c, eps
                )
                for bits in OFFSETS
            ):
                kernel += 1
            else:
                split += 1
                for bits in OFFSETS:
                    children.add(tuple(sorted(2 * k + b for k, b in zip(box, bits))))
                continue
            copies = factorial(5) // prod(factorial(v) for v in Counter(box).values())
            covered += Fraction(copies, n**5)
        counts.append((level, len(boxes), radial, kernel, split))
        if not children:
            assert covered == 1
            return counts
        boxes = children
        small_at_vertex.cache_clear()
    raise AssertionError("Reached the depth limit with unclassified boxes")


if __name__ == "__main__":
    for population, radius, a, b, c, eps in CASES:
        assert min(a, b, c) >= 0 and 0 <= eps < 1000
        rows = verify(radius, a, b, c, eps)
        count_bound = Fraction(1000 + 5 * a + 10 * b + 10 * c - eps, 1000 - eps)
        assert count_bound < population
        ratio_squared = Fraction(population, 16) ** 2 * Fraction(radius, 2000) ** 5
        assert ratio_squared < Fraction(99734, 100000) ** 2 < 1
        print(
            f"N={population}: {sum(r[1] for r in rows)} boxes, depth {rows[-1][0]}, "
            f"volume 1, population bound {count_bound}, squared ratio < {ratio_squared}."
        )
