"""Integer checks on plaquette curl, tree and constant flux. Python 3."""
from itertools import combinations, product
from math import prod
import json


def det(rows):
    a = [r[:] for r in rows]
    d, sign = 1, 1
    for k in range(len(a)):
        i = next((j for j in range(k, len(a)) if a[j][k]), None)
        if i is None:
            return 0
        if i != k:
            a[k], a[i], sign = a[i], a[k], -sign
        t = a[k][k]
        for j in range(k + 1, len(a)):
            for h in range(k + 1, len(a)):
                a[j][h], rem = divmod(a[j][h]*t - a[j][k]*a[k][h], d)
                assert rem == 0
        d = t
    return sign*d


def gram(a):
    cols = list(zip(*a))
    return [[sum(x*y for x, y in zip(r, s)) for r in cols] for s in cols]


def check(L):
    pts = list(product(*(range(m) for m in L)))
    v = prod(L)
    dims = range(4)
    links = list(product(pts, dims))

    def up(x, i):
        return x[:i] + ((x[i]+1) % L[i],) + x[i+1:]

    def tree(x, i, d=4):
        return not any(x[i+1:d]) and x[i] < L[i]-1

    free = [(x, i) for x, i in links if not tree(x, i)
            and not (x[i] == L[i]-1 and sum(x) == x[i])]
    assert len(free) == 3*(v-1)
    index = {e: j for j, e in enumerate(free)}
    grad = [[int(up(x, i) == y)-int(x == y) for y in pts[1:]]
            for x, i in links]
    tau = det(gram(grad))
    D, tri, seams = [], [], []
    for i, j in combinations(dims, 2):
        rows = []
        for x in pts:
            row = [0]*len(free)
            for e, s in [((x, i), 1), ((up(x, i), j), 1),
                         ((up(x, j), i), -1), ((x, j), -1)]:
                if e in index:
                    row[index[e]] += s
            D.append(row)
            rows.append(row)
            if not any(x[j+1:]) and (x[j] < L[j]-1 or tree(x, i, j)):
                tri.append(row)
        assert all(sum(c) == 0 for c in zip(*rows))
        seams.append([int(x[i] == L[i]-1 and x[j] == L[j]-1) for x in pts])
        assert sum(seams[-1])*L[i]*L[j] == v
    assert len(tri) == len(free) and abs(det(tri)) == 1
    G = gram(D)
    assert det(G) == v*tau*tau
    # Check the rank after adjoining all six centered seam products.
    for r, row in enumerate(D):
        t, h = divmod(r, v)
        row.extend((v*s[h]-sum(s)) if t == i else 0 for i, s in enumerate(seams))
    for j in range(6):
        assert det(gram([row[:len(free)]+[row[len(free)+j]] for row in D])) == 0
    # Removing a nonzero curl row must alter the determinant.
    if free:
        a = next(r[:len(free)] for r in D if any(r[:len(free)]))
        pert = [[c-x*y for c, y in zip(row, a)] for row, x in zip(G, a)]
        assert 0 <= det(pert) < v*tau*tau
    return [list(L), len(free), tau]


shapes = [(1, 1, 1, 1), (1, 1, 1, 2), (2, 1, 3, 1), (1, 2, 2, 2),
          (1, 1, 3, 4), (2, 2, 2, 2), (3, 2, 2, 2), (2, 3, 1, 4)]
print(json.dumps(dict(shape_freeColumns_trees=[check(L) for L in shapes])))
