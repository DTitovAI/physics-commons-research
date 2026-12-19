"""Exact finite controls for the revised lemmas. Python 3.9+, standard library."""
from fractions import Fraction as F
from itertools import product, accumulate

assert __debug__


def psd(matrix):
    """Repeated scalar Schur complement, with a separate zero-pivot test."""
    a = [row[:] for row in matrix]
    while a:
        d = a[0][0]
        if d < 0 or (not d and any(a[0])):
            return False
        a = [[a[i][j] - (a[i][0]*a[0][j]/d if d else F(0))
              for j in range(1, len(a))] for i in range(1, len(a))]
    return True


def solve(a, b):
    """One solution in the possibly singular consistent case."""
    n = len(b)
    c = [row[:] + [y] for row, y in zip(a, b)]
    pivots = []
    for j in range(n):
        r = len(pivots)
        t = next((i for i in range(r, n) if c[i][j]), None)
        if t is None:
            continue
        c[r], c[t] = c[t], c[r]
        c[r] = [x/c[r][j] for x in c[r]]
        for i in range(n):
            if i != r:
                c[i] = [x-c[i][j]*y for x, y in zip(c[i], c[r])]
        pivots.append(j)
    w = [F(0)]*n
    for i, j in enumerate(pivots):
        w[j] = c[i][-1]
    assert [sum(x*y for x, y in zip(row, w)) for row in a] == b
    return w, len(pivots) < n


def gram(q):
    size = len(q)
    assert size % 2 == 0
    rng = range(size)
    norm = sum(v*v for v in q)
    zzt = [[F(x*y, norm) for y in q] for x in q]
    half = [[(F(i == j)-zzt[i][j])/2 for j in rng] for i in rng]
    for p in range(size//2+1):
        low = F(sum(x*x for x in q[:p]), norm)
        high = F(sum(x*x for x in q[size-p:]), norm)
        if 4*(1-low)*high > low*(1-high):
            return None
    # Label first-copy vectors 0,...,N-1 and second-copy vectors N,...,2N-1.
    keys = list(range(size, 2*size))
    g = {(size+i, size+j): half[i][j] for i in rng for j in rng}
    singular = 0
    for i in reversed(rng):
        nn = [j for j in keys if j < size or i+j-size >= size]
        b = [half[i][j] if j < size else -zzt[i][j-size] for j in nn]
        w, degenerate = solve([[g[x, y] for y in nn] for x in nn], b)
        singular += int(degenerate)
        residual = half[i][i] - sum(x*y for x, y in zip(w, b))
        assert residual >= 0
        for j in keys:
            g[i, j] = g[j, i] = sum((t*g[y, j] for t, y in zip(w, nn)), F(0))
        g[i, i] = half[i][i]
        keys.append(i)
        assert psd([[g[x, y] for y in keys] for x in keys])
    r = [[(g[i, size+j]+g[j, size+i])/2 for j in rng] for i in rng]
    for sign in (-1, 1):
        assert psd([[half[i][j]+sign*r[i][j] for j in rng] for i in rng])
    for i in rng:
        assert sum(r[i][j]*q[j] for j in rng) == 0
        for j in rng:
            assert r[i][j] == r[j][i]
            if i+j >= size:
                assert r[i][j]+zzt[i][j] == 0
    return singular


assert gram((1, 1, 0, 1)) is None
assert gram((1, 1, 1, 0)) is not None
vectors = [q for q in product((-1, 0, 1), repeat=4) if any(q)]
vectors += [(1, 0), (1, 1), (2, 1, 1, -1, 1, 0), (3, 2, 1, -1, 1, -1),
            (4, -2, 0, 2, -1, 1, 0, -1), (0, 0, 1, 1, 0, 0)]
tests = [gram(q) for q in vectors]
print('Gram inputs', len(tests), 'completed', sum(x is not None for x in tests),
      'rejected by cuts', tests.count(None), 'singular insertions', sum(x or 0 for x in tests))
assert sum(x or 0 for x in tests) > 0


def delay(lengths):
    m = sum(lengths)
    h = F(1, len(lengths))
    # Zero departures in the last block. All earlier unmarked departures
    # arrive at the next mark. Marked departures can stay in their cell.
    a = [h*F(i+1, m+1) if i < m-lengths[-1] else F(0) for i in range(m)]
    f = [F(0)]*m
    ell, ks = [], []
    for k in lengths:
        l = len(ell)
        ell += [l]*k
        ks += [k]*k
        for i in range(l, l+k):
            if a[i]:
                f[i if i == l else l+k] += a[i]
    P, B = list(accumulate(a)), list(accumulate(f))
    G = [F(i+2, m+1) for i in range(m)]
    E = [P[i]-B[i] for i in range(m)]
    assert sum(h/k for k in ks) == 1
    for i, l in enumerate(ell):
        assert P[l] >= B[i]
    for R in range(1, 6):
        error = []
        for i, l in enumerate(ell):
            r, k = i-l, ks[i]
            if r >= R:
                terms = a[i-R+1:i+1]
            else:
                j = i+min(k-1-r, R-r)
                terms = a[l+1:i+1]+f[i+1:j+1]
            assert E[i] >= sum(terms) and len(terms) == min(R, k-1)
            err = sum(abs(a[j]-h*G[j])+abs(f[j]-h*G[j])
                      for j in range(max(0, i-R), min(m, i+R+1))) + R*h*F(R, m+1)
            assert E[i]+err >= h*G[i]*min(R, k-1)
            error.append(err)
        for lo, hi in [(0, m), (1, m-1)]:
            cells = range(lo, hi)
            assert sum(h/ks[i] for i in cells) <= 1
            for price in (F(0), F(2, 3), F(7, 2)):
                # The truncated minimum can use k=1,...,R+1 only, or R*c.
                rhs = -price
                for i in cells:
                    c = G[i]
                    rhs += h*min(R*c, min(c*(k-1)+price/k for k in range(1, R+2)))
                assert sum(E[i]+error[i] for i in cells) >= rhs


partitions = list(product(range(1, 5), repeat=3))
for lengths in partitions:
    delay(lengths)
print('Delay partitions', len(partitions), 'radii 1..5, full and clipped intervals, three dual prices.')
print('Exact finite controls only. The continuum passages require the written argument.')
