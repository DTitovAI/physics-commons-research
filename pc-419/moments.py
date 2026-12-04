"""Enclose the uncapped photon-count moments for the single-pseudomode benchmark.

No external data or dependencies. The generator differentiates the probability-
generating operator at counting variable one, so all positive counts contribute.
"""
from fractions import Fraction as Q
from math import factorial
import json


def moment_generator(m_top):
    block = 3 * m_top + 1
    rows = [[] for _ in range(3 * block)]
    traces = []
    for d in range(3):
        start = d * block
        trace = [start]
        traces.append(trace)

        def jump(destination, source, coefficient):
            rows[destination].append((source, coefficient))
            if d:
                rows[destination].append((source - block, d * coefficient))

        jump(start, start + 2, 2)
        for m in range(1, m_top + 1):
            e = start + 3 * m - 2
            g, c = e + 1, e + 2
            trace.extend((e, g))
            # Variables are populations of |e,m-1>, |g,m> and the coherence / sqrt(m).
            rows[e].extend([(e, -2 * (m - 1)), (c, -4 * m)])
            rows[g].extend([(g, -2 * m), (c, 4 * m)])
            rows[c].extend([(e, 2), (g, -2), (c, 1 - 2 * m)])
            if m < m_top:
                jump(e, e + 3, 2 * m)
                jump(g, g + 3, 2 * (m + 1))
                jump(c, c + 3, 2 * (m + 1))
    return rows, traces


def outward(unit, value, upper=False):
    integer = (-(-value.numerator * unit // value.denominator) if upper
               else value.numerator * unit // value.denominator)
    return f"{integer // unit}.{integer % unit:0{len(str(unit)) - 1}d}"


def compute(M):
    rows, traces = moment_generator(M + 1)
    norm = Q(max(sum(abs(c) for _, c in row) for row in rows), 2)
    order = int(3 * norm) + 100
    remainder = norm**(order + 1) / factorial(order + 1) / (1 - norm / (order + 2))
    err = len(traces[0]) * remainder / 2
    assert err < Q(1, 10**20)
    x = [0] * len(rows)
    for n in range(M + 1):
        x[3 * n + 1] = 2**(M - n)
    totals = [sum(x[i] for i in trace) for trace in traces]
    denominator = 2**(M + 1)
    for j in range(1, order + 1):
        x = [sum(c * x[i] for i, c in row) for row in rows]
        denominator *= 2 * j
        totals = [2 * j * previous + sum(x[i] for i in trace)
                  for previous, trace in zip(totals, traces)]
    mass, mu, fact2 = (Q(t, denominator) for t in totals)
    tail = Q(1, 2**(M + 1))
    assert abs(mass - (1 - tail)) <= err
    # Each omitted Fock state obeys N <= n+1. Given n>M, n-M-1 is geometric
    # with mean one and variance two. Add tails to the unnormalized mixture.
    mean = [mu - err, mu + err + tail * (M + 3)]
    second = [fact2 + mu - 2 * err,
              fact2 + mu + 2 * err + tail * ((M + 3)**2 + 2)]
    assert mean[0] > 0
    variance = [second[0] - mean[1]**2, second[1] - mean[0]**2]
    relative = [second[0] / mean[1]**2 - 1, second[1] / mean[0]**2 - 1]
    unit = 10**11
    results = {key: [outward(unit, limits[0]), outward(unit, limits[1], True)]
               for key, limits in (('mean', mean), ('second moment', second),
                                   ('variance', variance), ('relative variance', relative))}
    return {'cutoff': M, 'Taylor degree': order, 'outward enclosures': results}


if __name__ == '__main__':
    print(json.dumps(compute(44), indent=2))
