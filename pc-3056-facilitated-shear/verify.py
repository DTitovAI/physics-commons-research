"""Exact finite controls for the reversible chain and the conductance barriers."""
from collections import Counter
from fractions import Fraction as F
from heapq import heappop, heappush
from itertools import product
import json


def gate(bit, eta):
    return F(1) if bit else eta


def occupied(mask):
    return bin(mask).count("1")


def rates(state, gate_name, rho, eta):
    """Full flip generator in units of r; final coordinates are d, f, s."""
    x, d, f = state[:-3], state[-3], state[-2]
    flips = [gate(left, eta) * (rho if bit == 0 else 1)
             for left, bit in zip((1,) + x[:-1], x)]
    return tuple(flips + [gate(x[-1], eta), F(1), gate(d if gate_name == "d" else f, eta) / 2])


def toggled(state, j):
    return state[:j] + (1 - state[j],) + state[j + 1:]


def law(state, rho):
    L = len(state) - 3
    return rho**sum(state[:L]) / ((1 + rho)**L * 8)


def equilibrium_check(L, rho, eta):
    states = list(product(range(2), repeat=L + 3))
    histograms = []
    for gate_name in ("d", "f"):
        hist = Counter()
        mean = F(0)
        removed = F(0)
        for st in states:
            pi = law(st, rho)
            v = rates(st, gate_name, rho, eta)
            hist[v] += pi
            mean += pi * v[-1]
            if st[-3 if gate_name == "d" else -2]:
                removed += pi * (1 - eta) / 2
            for j, value in enumerate(v):
                other = toggled(st, j)
                assert pi * value == law(other, rho) * rates(other, gate_name, rho, eta)[j]
        assert sum(hist.values()) == 1 and mean == (1 + eta) / 4
        assert removed / mean == (1 - eta) / (1 + eta)
        histograms.append(hist)
    assert histograms[0] == histograms[1]
    return len(histograms[0])


def solve(matrix, rhs):
    """Gaussian elimination over exact fractions."""
    a = [list(row) + [b] for row, b in zip(matrix, rhs)]
    n = len(a)
    for i in range(n):
        pivot = next(j for j in range(i, n) if a[j][i])
        a[i], a[pivot] = a[pivot], a[i]
        diag = a[i][i]
        a[i][i:] = [x / diag for x in a[i][i:]]
        for j in range(n):
            if j != i and a[j][i]:
                coeff = a[j][i]
                a[j][i:] = [y - coeff * x for x, y in zip(a[i][i:], a[j][i:])]
    return [row[-1] for row in a]


def full_stress_time(L, name, rho, eta):
    """Solve the full generator with the actual sign, including its unused control."""
    states = list(product(range(2), repeat=L + 3))
    index = {s: i for i, s in enumerate(states)}
    pi = [law(s, rho) for s in states]
    signs = [F(2 * s[-1] - 1) for s in states]
    # Add the stationary projection to -Q to fix the constant null mode.
    matrix = [pi.copy() for _ in states]
    for i, st in enumerate(states):
        for j, value in enumerate(rates(st, name, rho, eta)):
            matrix[i][i] += value
            matrix[i][index[toggled(st, j)]] -= value
    result = solve(matrix, signs)
    return sum(a * b * c for a, b, c in zip(pi, signs, result))


def killed_time(L, rho, eta):
    """A second system indexed by the excitation mask and the deep gate."""
    states = list(product(range(1 << L), range(2)))
    index = {s: i for i, s in enumerate(states)}
    matrix = [[F(0) for _ in states] for _ in states]
    for i, (mask, d) in enumerate(states):
        row = matrix[i]
        row[i] = gate(d, eta)
        for j in range(L):
            facilitated = j == 0 or mask & (1 << (j - 1))
            c = gate(facilitated, eta) * (1 if mask & (1 << j) else rho)
            row[index[(mask ^ (1 << j), d)]] -= c
            row[i] += c
        c = gate(mask & (1 << (L - 1)), eta)
        row[index[(mask, 1 - d)]] -= c
        row[i] += c
    result = solve(matrix, [F(1)] * len(states))
    return sum(rho**occupied(mask) * val for (mask, d), val in zip(states, result)) / (2 * (1 + rho)**L)


def minmax_height(L, M):
    """Smallest maximum stationary conductance exponent on a path to killing.

    M=None turns off blocked transitions. The algorithm has no East barrier formula.
    """
    queue = [(0, 0, 0)]
    seen = set()
    while queue:
        height, x, d = heappop(queue)
        if x < 0:
            return height
        if (x, d) in seen:
            continue
        seen.add((x, d))
        weight = occupied(x)

        def move(y, bit, base, allowed):
            if allowed or M is not None:
                extra = 0 if allowed else M
                heappush(queue, (max(height, base + extra), y, bit))

        move(-1, 0, weight, d == 1)
        move(x, 1 - d, weight, x & (1 << (L - 1)))
        for j in range(L):
            y = x ^ (1 << j)
            move(y, d, max(weight, occupied(y)), j == 0 or x & (1 << (j - 1)))
    raise RuntimeError("cemetery unreachable")


def elastic_check():
    # Two Gibbs-coupled slips. Energy difference 2K, exp(-2 beta K)=1/4.
    high = F(1, 4)
    eigenvalue = 1 + (1 - high) / (1 + high)
    for s, t in product((-1, 1), repeat=2):
        flip = (1 if s == t else high) / (1 + high)
        generator_on_stress = flip * (-2 * s - 2 * t)
        assert generator_on_stress == -eigenvalue * (s + t)
        assert (high if s == t else 1) * flip == (1 if s == t else high) * (1 - flip)
    return str(eigenvalue)


def main():
    rho, eta = F(1, 3), F(1, 27)
    hist = [equilibrium_check(L, rho, eta) for L in (1, 2, 3, 4)]
    times = {}
    for L in (1, 2):
        deep = full_stress_time(L, "d", rho, eta)
        fast = full_stress_time(L, "f", rho, eta)
        assert deep == killed_time(L, rho, eta)
        assert fast == (5 + eta) / (2 * (1 + 2 * eta))
        times[str(L)] = {"deep": str(deep), "fast": str(fast)}
    barriers = {}
    for M in (1, 2, 3, 6, None):
        measured = [minmax_height(L, M) for L in range(1, 9)]
        target = [L.bit_length() if M is None else min(M, L.bit_length()) for L in range(1, 9)]
        assert measured == target
        barriers[str(M) if M is not None else "hard"] = measured
    print(json.dumps({"equilibrium_joint_rate_histogram_sizes_L_1_to_4": hist,
                      "rho": str(rho), "eta": str(eta), "dimensionless_integrated_shear_times": times,
                      "stationary_attributable_fraction": str((1 - eta) / (1 + eta)),
                      "communication_heights_for_L_1_to_8_by_soft_cost": barriers,
                      "two_slip_heat_bath_eigenvalue": elastic_check()}, indent=2))


if __name__ == "__main__":
    main()
