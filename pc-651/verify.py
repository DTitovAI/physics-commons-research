"""Finite checks for the swap-symmetric bond comparison. Python with NumPy and SciPy."""
from fractions import Fraction as Q
from itertools import combinations
from math import floor, prod
import json

import numpy as np
from scipy.linalg import eigh


SPINE = [Q(1), Q(3, 4), Q(1, 2), Q(1, 4), Q(1, 16)]


def law(n, edges):
    weights = [
        prod((q for i, j, q in edges if ((x >> i) ^ (x >> j)) & 1), start=Q(1))
        for x in range(1 << n)
    ]
    total = sum(weights)
    return [w / total for w in weights]


def conductance(a, b):
    return a * b / (a + b) if a + b else Q(0)


def fibers(n):
    for x in range(1 << n):
        for site in range(n):
            if not (x >> site) & 1:
                yield x, x ^ (1 << site), site


def aligned(x):
    return (x & 3) in (0, 3)


def corr(mu, i, j):
    return sum(w * (1 - 2 * (((x >> i) ^ (x >> j)) & 1)) for x, w in enumerate(mu))


def gap(n, mu):
    lap = np.zeros((len(mu), len(mu)))
    for x, y, _ in fibers(n):
        rx = float(mu[y] / (mu[x] + mu[y]))
        ry = float(mu[x] / (mu[x] + mu[y]))
        lap[x, x] += rx
        lap[y, y] += ry
        lap[x, y] = lap[y, x] = -np.sqrt(rx * ry)
    low = eigh(lap, subset_by_index=[0, 1], eigvals_only=True)
    assert abs(low[0]) < 1e-11 and low[1] > 0
    return float(low[1])


def negative_inertia(n, mu, test):
    """Inertia of D(-L - test I) by exact rational symmetric elimination."""
    size = len(mu)
    mat = [[Q(0)] * size for _ in mu]
    for x, y, _ in fibers(n):
        c = conductance(mu[x], mu[y])
        mat[x][x] += c
        mat[y][y] += c
        mat[x][y] = mat[y][x] = -c
    for x in range(size):
        mat[x][x] -= test * mu[x]
    negatives = 0
    for k in range(size):
        pivot = mat[k][k]
        assert pivot, "choose another rational test point if a leading minor vanishes"
        negatives += pivot < 0
        for i in range(k + 1, size):
            if not mat[i][k]:
                continue
            multiplier = mat[i][k] / pivot
            for j in range(i, size):
                mat[j][i] -= multiplier * mat[j][k]
                mat[i][j] = mat[j][i]
    return negatives


def audit(label, arms, outside_edges, regime, certify=False):
    # Edges are parameterized by q = exp(-2J). Outside sites are numbered from zero.
    n = len(arms) + 2
    outer = [(i, j, Q(q)) for i, j, q in outside_edges]
    internal = [(i + 2, j + 2, q) for i, j, q in outer]
    internal += [(i, j + 2, Q(q)) for i in (0, 1) for j, q in enumerate(arms)]
    exterior = law(n - 2, outer)
    exterior_gap = gap(n - 2, exterior)
    endpoint = [Q(0) if aligned(x) else exterior[x >> 2] / 2 for x in range(1 << n)]
    assert sum(endpoint) == 1
    for x, y, site in fibers(n):
        c = conductance(endpoint[x], endpoint[y])
        if site < 2 or aligned(x):
            assert c == 0
        else:
            assert c == conductance(exterior[x >> 2], exterior[y >> 2]) / 2

    laws, gaps, p_align, brackets = [], [], [], []
    for q in SPINE:
        mu = law(n, internal + [(0, 1, q)])
        p = sum(w for x, w in enumerate(mu) if aligned(x))
        assert all(w == (1-p) * endpoint[x] for x, w in enumerate(mu) if not aligned(x))
        distance = gap(n, mu)
        correlation = corr(mu, 0, 1)
        assert correlation >= (1 - q) / (1 + q)
        for i, j in combinations(range(n), 2):
            assert distance <= float(1 - corr(mu, i, j)) + 1e-11
        if regime != 'comparison':
            assert distance <= exterior_gap + 1e-11
        laws.append(mu)
        gaps.append(distance)
        p_align.append(p)
        if certify:
            numerator = floor(distance * 100000)
            lo, hi = Q(numerator, 100000), Q(numerator + 1, 100000)
            neg = [negative_inertia(n, mu, bound) for bound in (lo, hi)]
            assert neg[0] == 1 and neg[1] >= 2
            brackets.append({"q": str(q), "lower": str(lo), "upper": str(hi), "inertias": neg})
    checked = strict_spine_fibers = 0
    for i, j in combinations(range(len(SPINE)), 2):
        alpha = p_align[i] / p_align[j]
        before, after = laws[i], laws[j]
        assert 0 < alpha < 1
        assert all(a == alpha * b + (1-alpha) * c for a, b, c in zip(before, after, endpoint))
        for x, y, site in fibers(n):
            slack = (conductance(before[x], before[y])
                     - alpha * conductance(after[x], after[y])
                     - (1-alpha) * conductance(endpoint[x], endpoint[y]))
            assert slack >= 0
            if site < 2:
                assert slack > 0
                strict_spine_fibers += 1
            checked += 1
        assert gaps[i] + 1e-11 >= min(gaps[j], exterior_gap)
        if regime == 'connected':
            assert gaps[i] > gaps[j] + 1e-10
        if regime == 'plateau':
            assert abs(gaps[j] - gaps[i]) < 1e-11
    row = {"graph": label, "spins": n, "exterior_gap": round(exterior_gap, 10),
           "full_gaps": [round(x, 10) for x in gaps], "exact_conductance_checks": checked,
           "strict_fibers_at_u_or_v": strict_spine_fibers}
    if brackets:
        row["full_spectrum_gap_brackets"] = brackets
    return row


def main():
    cases = [
        ("book with five unequal page couplings", ["2/3","1/2","4/7","1/3","3/5"], [], "connected"),
        ("four spins with unequal cross bonds", ["1/3","3/4"], [(0,1,"2/5")], "connected"),
        ("paired pages and an isolated page in the exterior", ["1/2","2/3","3/4"], [(0,1,"1/3")], "connected"),
        ("path exterior", ["1/3","1","2/5","3/4","1/2"],
         [(0,1,"1/2"),(1,2,"2/3"),(2,3,"1/3"),(3,4,"3/4")], "connected"),
        ("cycle exterior", ["1/2","3/4","1","4/7","2/3"],
         [(0,1,"1/4"),(1,2,"3/5"),(2,3,"1/2"),(3,4,"1/3"),(4,0,"3/4")], "connected"),
        ("triangle attached to an arbitrary bath at one vertex", ["1/4","1","1","1"],
         [(0,1,"1/2"),(0,2,"2/3"),(0,3,"1/4"),(1,2,"3/4"),(1,3,"1/3"),(2,3,"4/7")], "connected"),
        ("two contacts on a bridge of an exterior with cycles", ["1","1/2","1","2/3","1","1"],
         [(0,1,"4/7"),(1,2,"1/3"),(2,0,"1/2"),(1,3,"3/5"),(3,4,"2/5"),(4,5,"2/3"),(5,3,"3/4")], "connected"),
        ("unrestricted dense exterior and three contacts", ["1/3","2/5","3/4","1"],
         [(0,1,"2/3"),(0,2,"1/3"),(0,3,"3/4"),(1,2,"1/2"),(1,3,"3/5"),(2,3,"4/7")], "comparison"),
        ("disconnected slow pair", ["1","1"], [(0,1,"1/20")], "plateau"),
    ]
    results = [audit(*case, certify=(index == 2)) for index, case in enumerate(cases)]
    # Breaking the identical-neighborhood hypothesis invalidates the endpoint factorization.
    unequal = law(3, [(0,2,Q(1,3)), (1,2,Q(2,3))])
    ratio = unequal[1] / unequal[2]
    assert ratio != 1
    print(json.dumps({"spine_q_in_order_of_increasing_coupling": list(map(str, SPINE)),
                      "cases": results, "unequal_arm_anti_orientation_ratio": str(ratio),
                      "total_exact_conductance_checks": sum(r["exact_conductance_checks"] for r in results)},
                     indent=2))


if __name__ == "__main__":
    main()
