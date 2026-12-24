"""Finite geometry checks. Run with python3 -I -B paths.py."""
import json
from collections import Counter
assert __debug__


def walk(v, pieces):
    out = []
    for axis, size in pieces:
        for _ in range(abs(size)):
            w = list(v)
            w[axis] += 1 if size > 0 else -1
            w = tuple(w)
            out.append(tuple(sorted((v, w))))
            v = w
    return v, out


def fan(s, i, j):
    moves = []
    k = 1
    while k < s:
        assert walk((0, 0, 0), moves)[0] == (2*(k-1), i % k, j % k)
        for a in range(2*k):
            if i & k and a == i % k:
                moves.append((1, k))
            if j & k and a == k+j % k:
                moves.append((2, k))
            moves.append((0, 1))
        k *= 2
    assert walk((0, 0, 0), moves)[0] == (2*s-2, i, j)
    return moves


def weight(c):
    return sum(v*v for v in c.values())


totals = []
for R in (1, 2, 4, 8, 16, 32):
    ctr, tails = Counter(), Counter()
    squares = set()
    lengths = sorted({4*R, 16*R*R, max(1, 4*R-3)})
    if R > 8:
        lengths = lengths[:2]
    counts = {m: Counter() for m in lengths}
    for i in range(R):
        for j in range(R):
            moves = fan(R, i, j)
            start = (0, 0, 0)
            _, edges = walk(start, moves)
            ctr.update(edges)
            base, edges = walk(start, moves+[(0, i+2)])
            assert len(set(edges)) == len(edges)
            tails.update(edges)
            assert base == (2*R+i, i, j)
            end, loop = walk(base, [(0, 4*R), (1, 4*R), (0, -4*R), (1, -4*R)])
            assert end == base and len(set(loop)) == 16*R
            assert not squares.intersection(loop)
            squares.update(loop)
            active = [(p, q) for p, q in loop if p[0] != q[0] and
                      3*R <= p[0] < 6*R and -R < p[1] < 2*R-1]
            assert len(active) == 3*R
            assert all(p[1:] == (i, j) for p, q in active)
            for m, c in counts.items():
                other = [(a, l if a == 0 else -l) for a, l in reversed(moves)]
                end, path = walk(start, moves+[(0, m-4*(R-1))]+other)
                assert end == (m, 0, 0)
                assert len(set(path)) == len(path) <= m+4*R
                c.update(path)
    assert not squares.intersection(tails) and len(squares) == 16*R**3
    assert weight(ctr) <= 8*R**4 and weight(tails) <= 11*R**4
    for m, c in counts.items():
        assert weight(c) <= 16*R**4 + m*R**2
    totals.append([R, len(squares), weight(ctr), weight(tails)])
assert 64 > 16+64/16  # one shared straight lane of length 64 fails the fan bound for s=4
print(json.dumps(dict(columns=['R', 'square_edges', 'fan_squared_counts',
                               'connector_squared_counts'], rows=totals)))
