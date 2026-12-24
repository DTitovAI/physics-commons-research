"""Independent rational expansion of the free-cube certificate."""
from fractions import Fraction as F
from itertools import combinations, permutations
import json


def gram(v, w, a, d, c, t, one):
    return [[one-v, -c, -a, t], [-c, one-w, t, -d],
            [-a, t, a, -c], [t, -d, -c, d]]


def q(m, z):
    return sum(z[i]*z[j]*x for i, row in enumerate(m) for j, x in enumerate(row))


def certificate(one, v, a, d, c, r, s):
    t = (v-2*a-c-r)/2
    w = c+2*t+2*d+s
    m = gram(v, w, a, d, c, t, one)
    return (7*q(m, [1, -2, 2, -2]) + 90*q(m, [0, -1, 2, 1])
            + 3*q(m, [2, -1, 2, -2]) + 535*(one-v-2*a))


def determinant(m, indexes):
    total = F(0)
    for p in permutations(indexes):
        term = F(1)
        for a, b in zip(indexes, p):
            term *= m[a][b]
        inv = sum(x > y for x, y in combinations(p, 2))
        total += (-1)**inv * term
    return total


def feasible(x):
    v = 5*x
    m = gram(v, v, x, x, x, x, F(1))
    assert v >= F(4, 9) and 1-v-2*x >= 0
    minors = [determinant(m, subset) for n in range(1, 5)
              for subset in combinations(range(4), n)]
    assert len(minors) == 15 and min(minors) >= 0
    return str(v)


coef = [certificate(*[F(int(i == j)) for j in range(7)]) for i in range(7)]
assert coef == [675, -915, 0, 0, 0, 361, -121]
upper = -coef[0]/coef[1]
lower = F(4, 9)
conv = F(4, 3)
diff = [(F(1, 2)-p)*conv for p in (upper, lower)]
assert diff == [F(-58, 183), F(2, 27)]
assert F(16*18*20, 3*3*6) == F(320, 3)
assert F(3, 14)/3 == F(1, 2)-2*F(3, 14) == F(1, 14)
print(json.dumps(dict(coef=list(map(int, coef)), upper=str(upper),
                      signed=list(map(str, diff)),
                      feasible=[feasible(F(1, 10)), feasible(F(3, 25))]),
                 sort_keys=True))
