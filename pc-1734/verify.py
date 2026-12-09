"""Exact enumeration of the noisy-link examples in proof.md (Python 3.10+)."""

from fractions import Fraction
from itertools import product
from math import comb


def phase_weights(length, p):
    return [p ** z.bit_count() * (1 - p) ** (length - z.bit_count())
            for z in range(1 << length)]


def hamming_syndrome(word, length):
    value = 0
    for position in range(length):
        if word & (1 << position):
            value ^= position + 1
    return value


def count_report():
    p = Fraction(1, 10)
    for r in (2, 3, 4):
        length = 2**r - 1
        weights = phase_weights(length, p)
        best = [Fraction(0)] * (2**r)
        for word, weight in enumerate(weights):
            s = hamming_syndrome(word, length)
            best[s] = max(best[s], weight)
        attainable = sum(best)
        converse = sum(sorted(weights, reverse=True)[:2**r])
        formula = (1 - p)**length + length*p*(1 - p)**(length - 1)
        assert attainable == converse == formula
        print(f"phase noise m={length}, chi={length-r}, optimal error={1-formula}")
        if r == 3:
            assert 1 - formula == Fraction(93559, 625000)

    # Independently enumerate every success/erasure pattern for four attempts.
    losses = [1 - min(1, Fraction(2**sum(bits), 4))
              for bits in product((0, 1), repeat=4)]
    exact = sum(losses) / 16
    assert exact == Fraction(11, 64)
    print(f"heralded erasures chi=2, attempts=4, success=1/2: error={exact}")

    for m in range(1, 11):
        for probability in (Fraction(0), Fraction(1, 10), Fraction(1, 2)):
            weights = phase_weights(m, probability)
            mask = (1 << m) - 1
            decoded = sum(max(weights[z], weights[mask ^ z]) for z in range(1 << (m-1)))
            converse = sum(sorted(weights, reverse=True)[:1 << (m-1)])
            majority = sum(Fraction(comb(m, k)) * probability**k * (1-probability)**(m-k)
                           * (1 if 2*k < m else Fraction(1, 2))
                           for k in range(m//2 + 1))
            assert decoded == converse == majority
    print("complement decoder equals the separable-input converse for m=1..10 at three noise rates")


if __name__ == "__main__":
    count_report()
