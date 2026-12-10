"""Exact subdivision checks on every connected labelled graph with at most five vertices."""
from collections import deque
from itertools import combinations
import json


def distances(n, edges):
    neighbors = [[] for _ in range(n)]
    for i, j in edges:
        neighbors[i].append(j)
        neighbors[j].append(i)
    matrix = []
    for start in range(n):
        row = [None] * n
        row[start] = 0
        queue = deque([start])
        while queue:
            i = queue.popleft()
            for j in neighbors[i]:
                if row[j] is None:
                    row[j] = row[i] + 1
                    queue.append(j)
        if None in row:
            return None
        matrix.append(row)
    return matrix


def balanced(distance, steps):
    q, r = divmod(distance, steps)
    return (steps - r) * q * q + r * (q + 1) ** 2


def compose(a, b):
    return [[min(a[i][j] + b[j][k] for j in range(len(b))) for k in range(len(b))]
            for i in range(len(a))]


def main():
    count = pairs = 0
    sizes = {}
    for n in range(2, 6):
        edges = list(combinations(range(n), 2))
        sizes[n] = 0
        for mask in range(1 << len(edges)):
            d = distances(n, [edge for bit, edge in enumerate(edges) if mask & (1 << bit)])
            if d is None:
                continue
            sizes[n] += 1
            count += 1
            cost = [[v * v for v in row] for row in d]
            sliced = cost
            for m in range(1, 8):
                assert sliced == [[balanced(v, m) for v in row] for row in d]
                pairs += n * n
                sliced = compose(sliced, cost)
    return {"connected_labelled_graphs": count, "by_vertex_count": sizes,
            "ordered_pair_slice_tests": pairs, "slice_counts": list(range(1, 8))}


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
