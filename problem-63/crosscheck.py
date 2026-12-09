"""Cross-check polynomial reconstruction against edge-by-edge forest enumeration."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations
from math import prod
from random import Random

from certificate import CASES, certificate


def edge_counts(columns, marks):
    m, n = len(columns[0]), len(columns)
    marked = {(i, j): bit for j, labels in enumerate(marks) for i, bit in labels}
    edges = [(i, m+j, 1 if (i, j) in marked else weight, marked.get((i, j), 0))
             for j, weights in enumerate(columns) for i, weight in enumerate(weights)
             if weight]

    @lru_cache(None)
    def walk(k, labels):
        if k == len(edges):
            return (1, 0, 0, 0)
        i, j, weight, bit = edges[k]
        # Components with no endpoint among remaining edges may be forgotten.
        def remainder(parts):
            used = {v for a, b, _, _ in edges[k+1:] for v in (a, b)}
            norm = {}
            return tuple(norm.setdefault(c, len(norm)) if v in used else -1
                         for v, c in enumerate(parts))
        out = list(walk(k + 1, remainder(labels)))
        if labels[i] != labels[j]:
            merged = tuple(labels[i] if x == labels[j] else x for x in labels)
            for f, count in enumerate(walk(k + 1, remainder(merged))):
                out[f | bit] += weight * count
        return tuple(out)
    return walk(0, tuple(range(n + m)))


def difference(z):
    return z[1] * z[2] - z[0] * z[3]


def reconstruct(m, rates, name, coeff):
    marked = len(CASES[name])
    bg = rates[marked:]
    total = 0
    for (deg, power), number in coeff.items():
        if len(deg) > len(bg):
            continue
        prefactor = prod(r**a for r, a in zip(rates, power))
        orderings = set(permutations(deg))
        for active in combinations(range(len(bg)), len(deg)):
            passive = prod((1+m*t)**2 for j, t in enumerate(bg) if j not in active)
            monomials = sum(prod(bg[j]**u for j, u in zip(active, ordering))
                            for ordering in orderings)
            total += number * prefactor * passive * monomials
    return total


def check():
    num = 0
    for m, rate_lists in [(2, [(2,5,7)]), (3, [(4,3,1)]),
                          (4, [(2,3), (1,2,3,5), (3,1,4,1,5,9),
                               (Fraction(1,2), Fraction(3,5), Fraction(7,4))]),
                          (5, [(2,3), (1,4,2), (1,2,3,5)]),
                          (6, [(2,5), (5,1,7), (1,2,3,5)])]:
        coeff = certificate(m)
        for rates in rate_lists:
            for name, marks in CASES.items():
                z = edge_counts([[t]*m for t in rates], marks)
                assert difference(z) == reconstruct(m, rates, name, coeff[name]) > 0
                num += 1
                if m == 4 and rates == (1,2,3,5) and name == "disjoint":
                    total = z[0] + rates[0]*z[1] + rates[1]*z[2] + rates[0]*rates[1]*z[3]
                    cov = Fraction(-rates[0]*rates[1]*difference(z), total**2)
                    print("K(4,4), rates 1,2,3,5, disjoint: counts", z,
                          "difference", difference(z), "covariance", cov)
    print("Independent inclusion/exclusion and polynomial evaluations agree:", num)


def search(seed=6309, trials=160):
    rng = Random(seed)
    outcomes = Counter()
    for i in range(trials):
        m, n = 4, 3 + i % 4
        column = [[rng.choice((0,1,1,2,3,7,19,61)) for _ in range(m)] for j in range(n)]
        name = list(CASES)[i % len(CASES)]
        marks = CASES[name]
        for j, labels in enumerate(marks):
            for site, _ in labels:
                column[j][site] = rng.choice((1,2,3,7,19,61))
        delta = difference(edge_counts(column, marks))
        outcomes[(delta > 0) - (delta < 0)] += 1
        if delta < 0:
            print("Positive covariance candidate", column, marks, delta)
    print("Independently varied weights and missing edges:", trials, "seed", seed,
          "negative/zero/positive covariance", [outcomes[s] for s in (1,0,-1)])


if __name__ == "__main__":
    check()
    search()
