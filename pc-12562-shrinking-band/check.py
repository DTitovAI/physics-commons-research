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

square = [[1, 2], [0, 3], [0, 3], [1, 2]]
pair = [[1], [0]]
# det(I-P_square)=3/4, det(I-P_pair)=15/16
factor = Q(15,16)**2 / Q(3,4)
for p in (Q(1,9), Q(1,2), Q(8,9)):
    pi, kernels4, laws = kernels(square, p)
    two, _, _ = kernels(pair, p)
    ratios = [pi[i]/(two[i % 4]*two[i//4]) for i in range(16)]
    assert 1 < max(ratios) <= factor
    for u in product((0,1), repeat=4):
        for i in range(4):
            if u[i]:
                continue
            for cutoff in range(1,5):
                tail = lambda t: sum(w for x,w in laws[t].items() if count(x)>=cutoff)
                assert tail(u) <= tail(plus(u,i))
    print("p", p, "max atom ratio", max(ratios), "bound", factor)
# Test the concavity sign including negative potentials, an exact threshold and a sink.
tests = 0
for w in product(range(-2,4), repeat=4):
    for x, row in enumerate(square):
        z = [min(u,1) for u in w]
        lap = lambda f: 4*f[x]-sum(f[j] for j in row)
        assert lap(z) >= (w[x]<1)*lap(w)
        tests += 1
for d in range(2,101):
    assert 5 + max(Q(12,d),Q(5*(d-2),2)) < 3*d+6
print("signed truncations", tests)
print("finite checks passed")
