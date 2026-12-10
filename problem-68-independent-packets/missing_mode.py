"""Cross-check the sharp five-mode GHZ fidelity by exact projected permanents."""
import json
from fractions import Fraction
from itertools import combinations, permutations, product
from math import prod


def vacuum_probability(z):
    norm = sum(t*t for t in z)
    zero, one = (0, 2, 4), (1, 3, 5)
    def projected_permanent(left, right):
        return sum(prod(norm * int(i == j) - z[i]*z[j] for i, j in zip(left, perm))
                   for perm in permutations(right))
    numerator = (projected_permanent(zero, zero) + projected_permanent(one, one)
                 + 2 * projected_permanent(zero, one))
    pair_terms = sum((z[i]*z[j])**2 for triplet in [zero,one] for i,j in combinations(triplet,2))
    triple = sum(prod(z[i] for i in triplet) for triplet in [zero,one])
    assert numerator == norm**3 + 2*norm*pair_terms - 6*triple**2
    return Fraction(numerator, 2*norm**3)


def verify():
    count = 0
    best = Fraction(0)
    for entries in product((0,1,2), repeat=6):
        if not any(entries):
            continue
        for sign in (-1,1):
            z = (sign * entries[0],) + entries[1:]
            value = vacuum_probability(z)
            assert 0 <= value <= Fraction(3,4)
            best = max(best, value)
            count += 1
    witness = (1,0,1,0,0,0)
    assert vacuum_probability(witness) == best == Fraction(3,4)
    return {"projected_permanent_checks":count, "maximum": str(best),
            "saturating_missing_mode_before_normalizing": list(witness)}


if __name__ == "__main__":
    print(json.dumps(verify(),indent=2))
