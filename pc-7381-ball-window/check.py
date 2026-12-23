"""Exact finite checks, using individual moves instead of the stack equations."""
from fractions import Fraction as Q
from itertools import product

assert __debug__


def plus(t, i):
    a = list(t)
    a[i] = abs(a[i]) + 1
    return tuple(a)


def transition(t, adj, p):
    # -1 is a sleeper. Choose a largest active count.
    v = t.index(max(t))
    assert t[v] > 0
    if t[v] == 1:
        z = list(t)
        z[v] = -1
        yield tuple(z), p
    jump = (1-p if t[v] == 1 else Q(1))/4
    z = list(t)
    z[v] -= 1
    for w in adj[v]:
        yield plus(z, w), jump
    if len(adj[v]) < 4:
        yield tuple(z), (4-len(adj[v]))*jump


def solve(adj, p, starts):
    n = len(adj)
    pending = list(starts)
    equations, known = {}, {}
    while pending:
        t = pending.pop()
        if t in equations or t in known:
            continue
        if max(t) <= 0:
            known[t] = {sum((-x) << i for i, x in enumerate(t)): Q(1)}
            continue
        r = {}
        for z, a in transition(t, adj, p):
            if a:
                r[z] = r.get(z, Q(0))+a
                pending.append(z)
        assert sum(r.values()) == 1
        equations[t] = r
    # Eliminate transient states, removing loops by geometric summation.
    back = []
    while equations:
        t = min(equations, key=lambda u: (len(equations[u]), u))
        r = equations.pop(t)
        d = 1-r.pop(t, Q(0))
        assert d > 0
        r = {z: a/d for z, a in r.items()}
        back.append((t, r))
        for row in equations.values():
            if t in row:
                c = row.pop(t)
                for z, a in r.items():
                    row[z] = row.get(z, Q(0))+c*a
    for t, r in reversed(back):
        prob = {}
        for z, a in r.items():
            for key, v in known[z].items():
                prob[key] = prob.get(key, Q(0))+a*v
        assert sum(prob.values()) == 1 and min(prob.values()) >= 0
        known[t] = prob
    return known


def count(mask):
    return bin(mask).count("1")


def apply(law, kernel):
    result = {}
    for x, a in law.items():
        for y, b in kernel[x].items():
            result[y] = result.get(y, Q(0))+a*b
    return result


def kernels(adj, p):
    n = len(adj)
    stable = [tuple(-((mask >> i) & 1) for i in range(n)) for mask in range(1 << n)]
    one = (1,)*n
    starts = [plus(t, i) for i in range(n) for t in stable]
    starts += list(product((0, 1), repeat=n))
    laws = solve(adj, p, starts)
    pi = laws[one]
    matrices = [{x: laws[plus(t, i)] for x, t in enumerate(stable)} for i in range(n)]
    for k in matrices:
        assert apply(pi, k) == pi
    return pi, matrices, laws

# The radius-sqrt(2) open ball in dimension two is a five-site star.
adj = [[1,2,3,4],[0],[0],[0],[0]]
pi, keys, laws = kernels(adj, Q(1,2))
for i in range(5):
    for j in range(i):
        for u in range(32):
            assert apply(keys[i][u],keys[j]) == apply(keys[j][u],keys[i])
green = [[Q(4,3) if x==y==0 else Q(1,3) if x*y==0
          else int(x==y)+Q(1,12) for y in range(5)] for x in range(5)]
assert list(map(sum, green)) == [Q(8,3)]+[Q(5,3)]*4
for x, w in enumerate(green):
    for j,row in enumerate(adj):
        assert w[j]-sum(w[k] for k in row)/4 == int(x==j)
    f = [min(2*y,1) for y in w]
    assert all(4*f[i]>=sum(f[k] for k in row) for i,row in enumerate(adj))
    for word in product(range(5),repeat=3):
        law={0:Q(1)}
        rhs=Q(1)
        for j in word:
            law=apply(law,keys[j])
            rhs*=1+Q(1,4)*f[j]
        def score(m):
            v=Q(1)
            for i,y in enumerate(f):
                if (m>>i)&1:
                    v*=1+Q(1,4)*y
            return v
        assert sum(a*score(m) for m,a in law.items())<=rhs
def ratio(word):
    return min(sum(row[i] for i in word)/sum(row) for row in green)
assert ratio(range(5))==1 and ratio([1]*5)<1
print("stationarity under every drive, 320 commutation and 625 product tests")
print("minimum ratios for five additions, balanced and repeated leaf", ratio(range(5)), ratio([1]*5))
print("finite checks passed")
