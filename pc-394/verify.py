"""Finite checks of the heat moments, microscopic currents and example in PC-394."""
from fractions import Fraction as F
from math import exp, isclose, log, tanh
from random import Random


def moment_cap(d, m):
    p = min(1 / d, exp(-m))
    return d * p * log(1 / p) ** m


def check_moments():
    cases = 0
    rng = Random(394)
    for d in range(1, 41):
        for m in (1, 2):
            peak = min(1 / d, exp(-m))
            cap = moment_cap(d, m)
            assert isclose(d * peak * log(1 / peak) ** m, cap)
            if d >= 8:
                assert isclose(cap, log(d) ** m)
            for _ in range(40):
                samples = [rng.expovariate(1) ** 3 for _ in range(d)]
                scale = rng.random() / sum(samples)
                ps = [scale * x for x in samples]
                # Reverse rates have a unit cap and are greater than the forward rates.
                vs = [p + rng.random() * (1 - p) for p in ps]
                moment = sum(p * log(v / p) ** m for p, v in zip(ps, vs))
                assert moment <= cap + 1e-12
                cases += 1
    return cases


def stationary_distribution(matrix):
    """Solve pQ=0 with sum p=1 by rational elimination."""
    n = len(matrix)
    a = [[matrix[j][i] for j in range(n)] + [F(0)] for i in range(n - 1)]
    a.append([F(1)] * (n + 1))
    for col in range(n):
        pivot = next(row for row in range(col, n) if a[row][col])
        a[col], a[pivot] = a[pivot], a[col]
        divider = a[col][col]
        a[col] = [x / divider for x in a[col]]
        for row in range(n):
            if row != col and a[row][col]:
                multiple = a[row][col]
                a[row] = [x - multiple * y for x, y in zip(a[row], a[col])]
    dist = [row[-1] for row in a]
    assert min(dist) > 0 and sum(dist) == 1
    assert all(sum(dist[i] * matrix[i][j] for i in range(n)) == 0 for j in range(n))
    return dist


def star_rates(d, t):
    # t=exp(F/2). The hot and cold forward/reverse ratios are t/d and 1/(dt).
    s = t / (1 + t)
    return s / d, 1 - s, (1 - s) / d, s


def solve_network(rates):
    d = len(rates)
    matrix = [[F(0) for _ in range(d + 1)] for _ in range(d + 1)]
    for leaf, (up, back, cold_up, cold_back) in enumerate(rates, 1):
        matrix[0][leaf] = up + cold_up
        matrix[leaf][0] = back + cold_back
    for i, row in enumerate(matrix):
        row[i] = -sum(row)
    pi = stationary_distribution(matrix)
    currents = [pi[0] * up - pi[leaf] * back
                for leaf, (up, back, _, _) in enumerate(rates, 1)]
    # Cold draws positive heat on ascent. Take beta_h=1 and beta_c=2.
    hot = sum(float(j) * log(back / up) for j, (up, back, _, _) in zip(currents, rates))
    cold = sum(-float(j) * log(back / up) / 2
               for j, (_, _, up, back) in zip(currents, rates))
    sigma = sum(float(j) * log((hot_up * cold_back) / (hot_back * cold_up))
                for j, (hot_up, hot_back, cold_up, cold_back) in zip(currents, rates))
    assert isclose(sigma, -hot - 2 * cold, rel_tol=2e-12, abs_tol=2e-14)
    return max(-row[i] for i, row in enumerate(matrix)), pi, currents, hot, cold, sigma


def check_engines():
    homogeneous = heterogeneous = 0
    for d in (8, 9, 13, 17):
        for t in (F(9, 8), F(5, 4), F(4, 3), F(3, 2)):
            rates = [star_rates(d, t)] * d
            gamma, pi, currents, hot, cold, sigma = solve_network(rates)
            assert gamma == 1 and pi == [F(1, 2)] + [F(1, 2 * d)] * d
            assert sum(currents) == (t - 1) / (2 * (t + 1))
            eta = (hot + cold) / hot
            delta = 0.5 - eta
            q = log(d / t)
            assert isclose(q, 2 * log(d) / (2 + 2 * delta))
            assert isclose(hot + cold, eta * q * tanh(delta * q / 2) / 2)
            assert 0 < eta < 0.5 and hot > 0 and sigma > 0
            homogeneous += 1
            for minority in (1, 2, 3):
                # Several leaves now run backward and the exit rates differ between leaves.
                altered = [star_rates(d, 1 / t)] * minority + rates[minority:]
                for i, pair in enumerate(altered):
                    altered[i] = tuple(x * F(6 + i % 3, 8) for x in pair)
                gamma, _, currents, hot, cold, sigma = solve_network(altered)
                assert min(currents) < 0 < max(currents)
                assert hot > 0 and sigma > 0
                assert hot <= float(gamma) * log(d) + 1e-12
                assert hot ** 2 <= float(gamma) * log(d) ** 2 * sigma + 1e-12
                if hot + cold > 0:
                    efficiency = (hot + cold) / hot
                    cap = efficiency * float(gamma) * log(d) * min(1, 2 * (0.5 - efficiency) * log(d))
                    assert hot + cold <= cap + 1e-12
                heterogeneous += 1
    return homogeneous, heterogeneous


def check_limit():
    # log(2^k-1) is taken on a Python integer to avoid overflow at large k.
    targets = []
    for k in (8, 32, 128, 512, 4096, 65536):
        per_site_gap = log(2 ** k - 1) / (k + 1)
        power = (0.5 - 1 / k) * per_site_gap * tanh(per_site_gap / 2) / 2
        targets.append(power)
    limit = log(2) / 12
    assert all(a < b for a, b in zip(targets, targets[1:]))
    assert 0 < limit - targets[-1] < 4e-6
    return targets[-1], limit


if __name__ == "__main__":
    print("Local heat-moment checks:", check_moments())
    homogeneous, heterogeneous = check_engines()
    print("Rational stationary systems:", homogeneous, "uniform stars and", heterogeneous, "mixed-current stars")
    last, limit = check_limit()
    print("Power per constituent with unit rate at k=65536:", last, "analytic limit:", limit)
