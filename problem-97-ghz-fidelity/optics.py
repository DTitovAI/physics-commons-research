"""Reconstruct a balanced cyclic source with integer optical amplitudes."""
from itertools import product
import json
import sys


def columns(n):
    """Integers in a column have scale 1/2 in signal, 1/(2 sqrt(2)) in taps."""
    result = []
    for site in range(n):
        for lower_sign in (1, -1):
            next_site = (site + 1) % n
            result.append({
                2 * site: 1, 2 * site + 1: lower_sign,
                2*n + 2*site: 1, 2*n + 2*site + 1: 1,
                2*n + 2*next_site: lower_sign, 2*n + 2*next_site + 1: -lower_sign,
            })
    return result


def circuit(n):
    inputs = columns(n)
    matrix = []
    for mode in range(4*n):
        row = []
        for col in inputs:
            sign = col.get(mode, 0)
            row.append([2*sign, 0, 0, 0] if mode < 2*n else [0, sign, 0, 0])
        matrix.append(row)
    heralds = []
    zero = [0, 0, 0, 0]
    one = [1, 0, 0, 0]
    for bits in product(range(2), repeat=n):
        phase = (-1)**(n + sum(bits))
        local = [[[one, zero], [zero, [phase if j == 0 else 1, 0, 0, 0]]]
                 for j in range(n)]
        heralds.append({"clicks": [2*j + bit for j, bit in enumerate(bits)], "local": local})
    return {"n": n, "radicand": 2, "denominator": 4, "matrix": matrix, "heralds": heralds}


if __name__ == "__main__":
    print(json.dumps(circuit(int(sys.argv[1])), separators=(",", ":")))
