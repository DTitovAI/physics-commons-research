"""Independent, arbitrary-precision Python replay of the whole Bernstein cover."""

import sys
from math import prod
from pathlib import Path

import numpy as np


def halves(coefficients, axis):
    current = np.moveaxis(coefficients, axis, 0)
    left = np.empty_like(current)
    right = np.empty_like(current)
    for step in range(len(current)):
        left[step] = current[0]
        right[-1 - step] = current[-1]
        current = (current[:-1] + current[1:]) // 2
    return np.moveaxis(left, 0, axis), np.moveaxis(right, 0, axis)


def verify(filename):
    with Path(filename).open() as source:
        shape = tuple(map(int, source.readline().split()))
        assert len(shape) == 3
        values = [int(line) for line in source]
    assert prod(shape) == len(values)
    pending = [(0, np.array(values, dtype=object).reshape(shape))]
    leaves = max_depth = 0
    while pending:
        depth, coefficients = pending.pop()
        if coefficients.min() >= 0:
            leaves += 1
            max_depth = max(max_depth, depth)
            continue
        if depth >= 156:
            raise ArithmeticError("Unresolved Bernstein box")
        for child in halves(coefficients, depth % 3):
            pending.append((depth + 1, child))
    print(
        f"Python big-integer replay: {leaves} positive boxes, maximum depth {max_depth}."
    )


if __name__ == "__main__":
    verify(sys.argv[1])
