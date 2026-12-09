"""Independent ternary replay via Bernoulli probabilities and rational Taylor bounds."""

from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb

S = 10**7


def atan_interval(x):
    low = sum((-1) ** k * x ** (2 * k + 1) / (2 * k + 1) for k in range(12))
    return low, low + x**25 / 25


def pi_interval():
    a, b = atan_interval(Q(1, 5))
    c, d = atan_interval(Q(1, 239))
    lo, hi = Q(3141592653, 10**9), Q(3141592654, 10**9)
    assert lo < 16 * a - 4 * d <= 16 * b - 4 * c < hi
    return lo, hi


PI_LO, PI_HI = pi_interval()


def cos_series(x, degree):
    term = result = Q(1)
    for k in range(1, degree + 1):
        term *= -x * x / ((2 * k) * (2 * k - 1))
        result += term
    return result


@cache
def probability(n, k):
    # p = (1-cos(pi*k/n))/2. The integer endpoints are rounded outwards.
    if k == 0:
        return 0, 0
    if 2 * k == n:
        return S // 2, S // 2
    if 2 * k > n:
        lo, hi = probability(n, n - k)
        return S - hi, S - lo
    t = Q(k, n)
    low = (1 - cos_series(t * PI_LO, 8)) * S / 2
    high = (1 - cos_series(t * PI_HI, 7)) * S / 2
    return max(0, low.numerator // low.denominator), min(
        S, -((-high.numerator) // high.denominator)
    )


def vertex_weights(a, b, c):
    def elementary(j, negatives):
        return sum(
            (-1) ** k * comb(negatives, k) * comb(5 - negatives, j - k)
            for k in range(j + 1)
        )

    result = []
    for negatives in range(6):
        result.append(
            1000
            + sum(
                weight * elementary(j, negatives)
                for j, weight in enumerate((a, b, c), start=1)
            )
        )
    return result


def verify(population, radius, a, b, c, epsilon):
    bits = tuple(product(range(2), repeat=5))
    tris = tuple(product(range(3), repeat=5))
    boxes = [(0,) * 5]
    checked = 0
    weights = vertex_weights(a, b, c)
    sensitivity = max(abs(weights[k + 1] - weights[k]) for k in range(5))
    for level in range(10):
        n = 3**level

        @cache
        def small(q, denominator):
            # The distribution is maintained with denominator S**(number of trials).
            probabilities = [1, 0, 0, 0, 0, 0]
            width = 0
            for i, k in enumerate(q):
                lo, hi = probability(denominator, k)
                width += hi - lo
                rest = S - lo
                for j in range(i + 1, 0, -1):
                    probabilities[j] = (
                        probabilities[j] * rest + probabilities[j - 1] * lo
                    )
                probabilities[0] *= rest
            expectation = sum(w * p for w, p in zip(weights, probabilities))
            return expectation + sensitivity * width * S**4 <= epsilon * S**5

        children = []
        for box in boxes:
            checked += 1
            if 1000 * sum((k + 1) ** 2 for k in box) < radius * n * n:
                continue
            if all(
                small(tuple(sorted(k + bit for k, bit in zip(box, v))), n) for v in bits
            ):
                continue
            equal = [i for i in range(4) if box[i] == box[i + 1]]
            for offset in tris:
                if all(offset[i] <= offset[i + 1] for i in equal):
                    children.append(tuple(3 * k + o for k, o in zip(box, offset)))
        small.cache_clear()
        if not children:
            assert Q(weights[0] - epsilon, 1000 - epsilon) < population
            assert Q(population, 16) ** 2 * Q(radius, 2000) ** 5 < Q(99734, 100000) ** 2
            print(
                f"N={population}: ternary certificate, {checked} boxes, depth {level}."
            )
            return
        boxes = children
    raise AssertionError("Ternary covering did not finish")


if __name__ == "__main__":
    verify(17, 1950, 1000, 700, 300, 60)
    verify(18, 1900, 1134, 776, 309, 26)
    verify(19, 1860, 1220, 828, 319, 22)
    verify(20, 1827, 1312, 887, 331, 12)
