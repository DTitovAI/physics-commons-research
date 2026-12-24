"""Enumerate free diagonal cuts and check the rooted noncommutative face identity."""
import itertools
import json

axes = range(4)
pairs = list(itertools.combinations(axes, 2))


def move(x, i):
    return tuple(t + (i == j) for j, t in enumerate(x))


def swap(x, i, j):
    y = list(x)
    y[j], y[i] = x[i], x[j]
    return tuple(y)


def face(x, i, j):
    a, c = move(x, i), move(x, j)
    return (x, a, move(a, j), c)


def cuts(lo, hi):
    vertices = list(itertools.product(range(lo, hi+1), repeat=4))
    counts = []
    for i, j in pairs:
        count = 0
        for x in vertices:
            for u, v in pairs:
                if max(x[u], x[v]) == hi:
                    continue
                w = face(x, u, v)
                sign = [y[i]-y[j] for y in w]
                crossing = min(sign) < 0 < max(sign)
                assert crossing == ((i, j) == (u, v) and x[i] == x[j])
                if crossing:
                    count += 1
                    assert [swap(y, i, j) for y in w] == [w[k] for k in (0, 3, 2, 1)]
        assert count == (hi-lo)*(hi-lo+1)**2
        counts.append(count)
    return counts


def reverse(word):
    return [(y, x) for x, y in reversed(word)]


def reduce_word(word):
    out = []
    for x, y in word:
        if out and out[-1] == (y, x):
            out.pop()
        else:
            out.append((x, y))
    return out


def loop(i, j, k=None):
    o = (0,)*4
    p = o if k is None else move(o, k)
    vertices = [o] + list(face(p, i, j)) + [p, o]
    return [(x, y) for x, y in zip(vertices, vertices[1:]) if x != y]


def check_faces():
    checked = 0
    for i, j, k in itertools.permutations(axes, 3):
        x, y, z = loop(i, j), loop(j, k), loop(k, i)
        xp, yp, zp = loop(i, j, k), loop(j, k, i), loop(k, i, j)
        product = z + reverse(yp) + x + reverse(zp) + y
        assert reduce_word(product + reverse(xp)) == []
        for left, right in ((x, x), (xp, xp), (z, y), (yp, zp)):
            reflected = [(swap(a, i, j), swap(b, i, j)) for a, b in left]
            assert reflected == reverse(right)
        for a, b in z + yp:
            assert a[i] >= a[j] and b[i] >= b[j]
        checked += 1
    return checked


def incidence():
    o = (0,)*4
    edges = {frozenset(e) for e in loop(0, 1)}
    counts = {1: 0, 4: 0}
    for p in itertools.product(range(-1, 2), repeat=4):
        for i, j in pairs:
            f = face(p, i, j)
            shared = sum(frozenset(e) in edges for e in zip(f, f[1:]+f[:1]))
            if shared:
                counts[shared] += 1
    assert counts == {1: 20, 4: 1} and len(edges) == 4
    return counts


print(json.dumps(dict(axes_tested=check_faces(), odd=cuts(-2, 2),
                      even=cuts(-2, 3), face_counts=incidence()), sort_keys=True))
