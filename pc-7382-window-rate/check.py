"""Exact finite absorber and comparison tests. Python 3, standard library."""
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from itertools import product


def steps(domain, state, sleep, reverse):
    active = [i for i, a in enumerate(state) if a > 0]
    if not active:
        return {}
    i = active[-1 if reverse else 0]
    q = sleep if state[i] == 1 else F(0)
    w = defaultdict(F)
    if q:
        z = list(state)
        z[i] = -1
        w[tuple(z)] += q
    z = list(state)
    z[i] -= 1
    for x in neighbours(domain[i]):
        b = z[:]
        if x in domain:
            j = domain.index(x)
            b[j] = abs(b[j])+1
        w[tuple(b)] += (1-q)/(2*len(x))
    assert sum(w.values()) == 1
    return w


def neighbours(x):
    for j in range(len(x)):
        for delta in (-1, 1):
            yield x[:j]+(x[j]+delta,)+x[j+1:]


@lru_cache(None)
def law(domain, sleep, reverse=False):
    # Eliminate every transient state from the chain, retaining the
    # synthetic entry vertex None and all absorbing configurations.
    initial = (1,)*len(domain)
    rows = {None: {initial: F(1)}}
    todo = [initial]
    while todo:
        a = todo.pop()
        if a not in rows:
            rows[a] = steps(domain, a, sleep, reverse)
            todo.extend(rows[a])
    transient = [x for x in rows if x is not None and rows[x]]
    for x in sorted(transient, key=lambda y: -sum(map(abs, y))):
        row = rows.pop(x)
        escape = 1-row.pop(x, F(0))
        assert escape > 0
        for r in rows.values():
            if x in r:
                mass = r.pop(x)/escape
                for y, p in row.items():
                    r[y] = r.get(y, F(0))+p*mass
    out = {frozenset(z for z, a in zip(domain, x) if a): p
           for x, p in rows[None].items()}
    assert sum(out.values()) == 1 and len(out) == 2**len(domain)
    return out


@lru_cache(None)
def det(domain):
    n = len(domain)
    d = len(domain[0])
    a = [[F(x == y)-F(y in neighbours(x), 2*d) for y in domain]
         for x in domain]
    val = F(1)
    for i in range(n):
        val *= a[i][i]
        for j in range(i+1, n):
            t = a[j][i]/a[i][i]
            for k in range(i, n):
                a[j][k] -= t*a[i][k]
    assert val > 0
    return val


def main():
    domains = [tuple(product(*(range(n) for n in side)))
               for side in [(2,), (3,), (4,), (2, 2)]]
    counts = [0]*5
    strict = 0
    for u, s in product(domains, (F(1, 3), F(1, 2), F(3, 4))):
        whole = law(u, s)
        assert whole == law(u, s, True)
        counts[0] += 1
        for flags in product((0, 1), repeat=len(u)):
            if not 0 < sum(flags) < len(u):
                continue
            b = tuple(x for x, f in zip(u, flags) if f)
            c = tuple(x for x in u if x not in b)
            lb, lc = law(b, s), law(c, s)
            factor = det(b)*det(c)/det(u)
            separate = {x | y: p*q for x, p in lb.items() for y, q in lc.items()}
            for a, prob in whole.items():
                assert prob <= factor * separate[a]
                counts[1] += 1
            for k in range(1, len(u)+1):
                def tail(v):
                    return sum(p for a, p in v.items() if len(a) >= k)
                assert tail(whole) >= tail(separate)
                counts[2] += 1
            pfull = sum(p for x, p in whole.items() if set(b) <= x)
            assert pfull >= lb[frozenset(b)]
            strict += int(pfull > lb[frozenset(b)])
            counts[3] += 1
            assert whole[frozenset(u)] >= s**len(u)
            counts[4] += 1
    print("Exact rational checks on wired paths of 2, 3, 4 sites and a 2x2 square")
    print("Two legal schedules agree on", counts[0], "whole laws")
    print("Pointwise determinant comparisons:", counts[1])
    print("Total-mass tail comparisons:", counts[2])
    print("Full-window lower comparisons:", counts[3], "strict:", strict)
    print("No numerical check of an infinite-volume limit.")


if __name__ == "__main__":
    main()
