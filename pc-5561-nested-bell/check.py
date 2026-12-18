"""Exact tests of the five-party construction. Python 3.9+, standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def bits(i):
    return (i // 4, (i // 2) % 2, i % 2)


box = [(0, 3, 5), (0, 3, 4), (1, 2, 7), (0, 3, 6),
       (3, 4, 5), (3, 4, 4), (3, 5, 6), (3, 4, 6)]
for j in range(3):
    for x in range(8):
        flip = x ^ (4 >> j)
        if x < flip:
            def marginal(row):
                return Counter(bits(o)[:j] + bits(o)[j+1:] for o in row)
            assert marginal(box[x]) == marginal(box[flip])

g = [(0, 0), (3, 6), (5, 3), (6, 5)]
assert all(box[x].count(y) == 1 for x, y in g)
print("12 nonsignaling marginal tests. GYNI score 4/3")

# Expand p + r + G(q-p) + G'(s-r), including p and r by marginalization.
outer = [((0, 0), (0, 0)), ((1, 1), (1, 0)),
         ((0, 1), (1, 1)), ((1, 0), (0, 1))]
terms = Counter()
for i, (xs, ans) in enumerate(outer):
    if i % 2 == 0:
        for v in range(8):
            terms[(bits(0) + xs, bits(v) + ans)] += 1
    for x, y in g:
        terms[(bits(x) + xs, bits(y ^ (4 if i >= 2 else 0)) + ans)] += 2*(i % 2)-1
terms = {k: c for k, c in terms.items() if c}


def value(law):
    return sum(c * law(x, y) for (x, y), c in terms.items())


def triple(i, j, k):
    return int(any((i[x[0]], j[x[1]], k[x[2]]) == (x[1], x[2], x[0])
                   for x in product(range(2), repeat=3) if sum(x) % 2 == 0))


def member(word):
    a, b, c, d, e = word
    inner = (triple(a, b, c), triple(tuple(1-t for t in a), b, c))
    return triple(inner, d, e)


def row(word):
    v = 1
    for j, (a, b) in enumerate(word):
        stride = 3**j
        v = v | ((v << stride) if a else 0) | ((v << (2*stride)) if b else 0)
    return v


def rank(rows):
    pivots = {}
    for v in rows:
        while v:
            p = v.bit_length()
            if p not in pivots:
                pivots[p] = v
                break
            v ^= pivots[p]
    return len(pivots)


def witnessed(outer_word):
    def law(x, y):
        idx = sum(x[i]*(4 >> i) for i in range(3))
        count = sum(bits(v) == y[:3] for v in box[idx])
        return F(count, 3) * prod(outer_word[j][x[3+j]] == y[3+j] for j in range(2))
    return value(law)


low = witnessed(((0, 0), (0, 0)))
high = witnessed(((1, 1), (0, 0)))
assert (low, high) == (F(-1, 3), F(4, 3))
print("Expanded score, nonzero cells", len(terms), "witness values", low, high)
words = list(product(list(product(range(2), repeat=2)), repeat=5))
tight = []
for w in words:
    z = value(lambda x, y: int(tuple(a[t] for a, t in zip(w, x)) == y))
    assert z == member(w) and z in (0, 1)
    if z:
        tight.append(w)
for party in range(5):
    assert any(member(w) != member(w[:party] + ((1-w[party][0], 1-w[party][1]),) +
                                     w[party+1:]) for w in words)
assert len(words) == 1024 and len(tight) == 512
a, b = rank(map(row, words)), rank(map(row, tight))
print("Deterministic words", len(words), "tight", len(tight))
print("Homogeneous ranks modulo two", a, b)
assert (a, b) == (243, 242)
delta = F(1, 2 * len(tight) * 4**5)
assert (1-delta)*(1-F(1, len(tight))) + delta * 4**5 < 1
print("Single-copy separation above 1", delta * (high-1))
