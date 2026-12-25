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


def full(n, rate):
    # Shmalo, Prop. 1.2: compositions counted by their first part.
    t = 1/(2*rate)
    z = [F(0)]
    for j in range(1, n+2):
        z.append(F(1, j)+t*sum(z[j-i]/i for i in range(1, j)))
    return 1/((n+1)*z[-1])


def pgf(dist, z):
    return sum(a*z**len(u) for u, a in dist.items())


def upper(dist, n, z, a):
    return ((n+1)*pgf(dist, z))**a.denominator < z**(a.numerator*n)


def main():
    tests = 0
    for rate in (F(1, 10), F(1, 4), F(1, 2), F(1), F(3)):
        p = rate/(1+rate)
        for n in range(1, 5):
            domain = tuple((x,) for x in range(n))
            dist = law(domain, p)
            assert dist == law(domain, p, True)
            assert dist[frozenset(domain)] == full(n, rate)
            assert det(domain) == F(n+1, 2**n)
            avg = sum(len(x)*w for x, w in dist.items())
            for i in range(1, n):
                a, b = domain[:i], domain[i:]
                for x, w in dist.items():
                    assert w*(n+1) <= (i+1)*(n-i+1)*law(a, p)[x.intersection(a)]*law(b, p)[x.intersection(b)]
                    tests += 1
            if n == 4:
                grid = [F(2**j) for j in range(1, 10)]
                good = [(F(m, 100), z) for m in range(1, 100) for z in grid
                        if upper(dist, n, z, F(m, 100))]
                print("lambda", rate, "n", n, "lower", avg/(n+1),
                      "upper, z", min(good) if good else (1, None))
                if rate == F(1, 10):
                    print("C4 ascending", [str(sum(v for a, v in dist.items() if len(a)==j))
                                           for j in range(n+1)])
                    assert avg/5 == F(229349344825845385387,1826136366817620201265) > F(1,8)
                    assert upper(dist,4,F(8),F(13,25))
    print("20 absorption laws, reversed schedules, determinants and no-exit checks passed")
    print("atom-by-atom split checks", tests)


if __name__ == "__main__":
    main()
