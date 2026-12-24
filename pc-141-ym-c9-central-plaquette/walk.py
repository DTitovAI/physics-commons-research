"""Small, exact checks on the scalar walk and the degree-two Hodge convention."""
from collections import Counter
from itertools import combinations, product
import json

axes = range(4)
pairs = list(combinations(axes, 2))
o = (0, 0, 0, 0)


def sh(x, i, s):
    return tuple(y+s*(i == j) for j, y in enumerate(x))


def walk(w):
    v = Counter()
    for x, mass in w.items():
        v[x] += 8*mass
        for i, s in product(axes, (-1, 1)):
            v[sh(x, i, s)] += mass
    return v


def lap(w, x, i):
    return 2*w[x]-w[sh(x, i, 1)]-w[sh(x, i, -1)]


def deriv(data, adjoint=False):
    out = Counter()
    for (x, inds), val in data.items():
        for i in axes:
            if (i in inds) != adjoint:
                continue
            dst = tuple(sorted(set(inds) ^ {i}))
            sign = (-1)**sum(j < i for j in inds)
            out[sh(x, i, 1 if adjoint else -1), dst] += sign*val
            out[x, dst] -= sign*val
    return out


def hodge():
    for ij in pairs:
        src = {(o, ij): 1}
        first = deriv(deriv(src, True))
        second = deriv(deriv(src), True)
        for x in product(range(-1, 2), repeat=4):
            w = Counter({o: 1})
            for kl in pairs:
                assert first[x, kl]+second[x, kl] == (kl == ij)*sum(lap(w, x, i) for i in axes)
            assert first[x, ij] == sum(lap(w, x, i) for i in ij)
    return len(pairs)


def test(t):
    w = Counter({o: 1})
    g = Counter()
    for step in range(t):
        if step == t//2:
            half = w.copy()
        for x, mass in w.items():
            g[x] += mass*16**(t-step-1)
        w = walk(w)
    assert sum(w.values()) == 16**t and sum(g.values()) == t*16**(t-1)
    assert 2*sum(lap(g, o, i) for i in (0, 1)) == 16**t-w[o]
    assert all(sum(lap(g, x, i) for i in axes) == (x == o)*16**t-w[x] for x in w)
    for y in (o, (1, 0, 0, 0), (1, -1, 1, -1), (t, 0, 0, 0)):
        assert w[y] == sum(k*half[tuple(a+b for a, b in zip(x, y))] for x, k in half.items())
    return (t, w[o], len(w))


print(json.dumps(dict(slots=hodge(), checks=[test(t) for t in (2, 4, 6, 8)]),
                 sort_keys=True))
