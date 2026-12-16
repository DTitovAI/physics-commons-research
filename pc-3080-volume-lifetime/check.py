"""Exact discrete checks. Standard Python, independent of the lifetime proof."""
from collections import defaultdict, Counter
from math import isqrt

def magnet(width, height):
    n = width * height
    def idxy(x, y):
        return (x % width) + (y % height) * width
    edges, triples = [], []
    for y in range(height):
        for x in range(width):
            i = idxy(x, y)
            edges.extend([(i, idxy(x+1, y)), (i, idxy(x, y+1))])
            triples.append((idxy(x-1, y), i, idxy(x+1, y)))
    def column(s):
        # Matrix in units of J/8, q = 1/2, u = 1/8. Parallel edges count.
        def different(i, j):
            return ((s >> i) ^ (s >> j)) & 1
        col = defaultdict(int)
        col[s] = 0
        for i, j in edges:
            if different(i, j):
                col[s] += 8
                col[s ^ (1 << i) ^ (1 << j)] -= 4
        for i, j, k in triples:
            if different(i, k):
                col[s ^ (1 << j)] -= 1
        return dict(col)
    return column, edges

def audit():
    N = 512
    col, edges = magnet(3, 3)
    H = [col(s) for s in range(N)]
    sat = flips = 0
    for s, h in enumerate(H):
        assert all(H[t][s] == a == H[N-1-s][N-1-t] for t, a in h.items())
        b = h[s] // 8
        assert (b == 0) == (s in (0, N-1))
        off = sum(abs(a) for t, a in h.items() if t != s)
        assert off <= 6*b
        sat += int(b != 0 and off == 6*b)
        flips += sum(s.bit_count() != t.bit_count() for t in h)
        v = min(s.bit_count(), 9-s.bit_count())
        assert b >= isqrt(v)
    assert flips > 0
    print("3x3 torus, symmetric and spin-flip invariant, columns", N)
    print("number-changing entries", flips, "nonconstant columns saturating 3/4", sat)

    # Cancellations cannot eliminate the earliest propagation coefficient.
    # At order r to a site at distance r all changes must stay in the row.
    # Work instead with full 2D sparse columns for the first four powers.
    col, _ = magnet(11, 3)
    v = {1: 1}
    prop = []
    for r in range(1, 5):
        assert 1 << r not in v
        out = Counter()
        for s, x in v.items():
            for t, y in col(s).items():
                out[t] += x*y
        v = dict(out)
        prop.append(v[1 << r])
        assert (-1)**r * prop[-1] >= 4**r
    print("earliest one-flip entries of (8H0/J)^r", prop)
    assert prop == [-4, 16, -64, 256]

if __name__ == "__main__":
    audit()
