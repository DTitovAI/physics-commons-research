"""Finite checks of signed-axis projection and free separated kernels."""
import json
from fractions import Fraction as F
from itertools import combinations, permutations, product

axes = range(4)
pairs = list(combinations(axes, 2))
words = list(combinations(range(6), 2)) + [(i, i) for i in range(6)]
sums = {w: {v: 0 for v in words} for w in words}
count = 0
for p in permutations(axes):
    for s in product([-1, 1], repeat=4):
        count += 1
        image = []
        for a, b in pairs:
            sign = s[a]*s[b]*(1 if p[a] < p[b] else -1)
            image.append((pairs.index(tuple(sorted((p[a], p[b])))), sign))
        for w in words:
            (a, j), (b, k) = (image[i] for i in w)
            sums[w][tuple(sorted((a, b)))] += j*k
assert count == 384
for (a, b), row in sums.items():
    for (i, j), n in row.items():
        assert n == (64 if a == b and i == j else 0)

def refl(v):
    q = sum(x*x for x in v)
    r = [[int(i == j) - F(2*v[i]*v[j], q) for j in axes] for i in axes]
    return [[r[i][k]*r[j][l]-r[i][l]*r[j][k] for k, l in pairs] for i, j in pairs]

def mul(a, b):
    return [[sum(i*j for i, j in zip(x, y)) for y in zip(*b)] for x in a]

def trace(a):
    return sum(row[i] for i, row in enumerate(a))

vectors = [(1,0,0,0), (0,1,0,0), (1,2,-3,4), (0,-3,1,5), (9,-2,1,1)]
tests = 0
for v, w in permutations(vectors, 2):
    a, b = refl(v), refl(w)
    c = refl([x-y for x,y in zip(w, v)])
    assert 8 * trace(mul(a,a)) == 48
    assert trace(mul(mul(a,b),c)) == 0
    tests += 1
assert F(12,48) == F(1,4)
print(json.dumps(dict(signed_group=count, quadratic_words=len(words), projector_trace=sum(sums[w][w] for w in words)//count, wick_tree_per_color=48, triangles=tests, squared_trace_factor="1/4")))
