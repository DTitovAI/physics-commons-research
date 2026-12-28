"""Exact cubic field expansion, standard library, no input tables."""
from functools import lru_cache
from itertools import combinations
from collections import Counter

# A coordinate is x + 100*y + 10000*z. Walks here have length at most 10.
DIR = (1, -1, 100, -100, 10000, -10000)
ONE = {(0, 0): 1}


def mul(a, b, m):
    result = {}
    for (r, s), v in a.items():
        for (i, j), u in b.items():
            if r + i <= m:
                k = (r+i, s+j)
                result[k] = result.get(k, 0) + v*u
    return {k: v for k, v in result.items() if v}


def dist(pos):
    z = (pos+5000)//10000
    y = (pos-10000*z+50)//100
    x = pos-10000*z-100*y
    return abs(x)+abs(y)+abs(z)


def shift(state, d, horizon):
    out = []
    for v, a in state.items():
        w = v-d
        # A removed site or a change of its own field must be reached
        # by a walk to affect the series. At order m the radius is m-1.
        if dist(w) <= horizon:
            out.append((w, a))
    return tuple(sorted(out))


@lru_cache(maxsize=35000)
def spin(m, state):
    # state: -1 denotes a deleted vertex. Positive integers count the
    # incident activity changes by a factor 1/y already received here.
    mods = dict(state)
    shift_y = 3-mods.get(0, 0)
    assert mods.get(0, 0) != -1
    if m == 1:
        return {(1, shift_y): 1}
    mods[0] = -1
    prod = ONE
    for d in DIR:
        if mods.get(d) == -1:
            continue
        sub = spin(m-1, shift(mods, d, m-2))
        factor = ONE.copy()
        for (i, j), a in sub.items():
            factor[i, j-1] = factor.get((i, j-1), 0)+a
            factor[i, j] = factor.get((i, j), 0)-a
        prod = mul(prod, factor, m-1)
        mods[d] = mods.get(d, 0)+1
    odds = {(i+1, j+shift_y): a for (i, j), a in prod.items()}
    total = {}
    power = odds
    for n in range(1, m+1):
        for k, a in power.items():
            total[k] = total.get(k, 0) + (a if n % 2 else -a)
        if n < m:
            power = mul(power, odds, m)
    return {k: a for k, a in total.items() if a}


def cubic(order=10):
    assert 1 <= order <= 10
    p = spin(order, ())
    assert all(1 <= j <= order and 0 <= k <= 3*j for j, k in p)
    g = [[1]]+[[ -p.get((j, k), 0) for k in range(3*j+1)] for j in range(1, order+1)]
    assert all(sum(a) == (-1)**j for j, a in enumerate(g))
    return g


def torus(L, order):
    # Direct subset counts by boundary size on the torus, independent of spin().
    # Translation permits forcing one of r selected vertices to be site 0.
    V = L**3
    edges = []
    for i in range(V):
        for d in (1, L, L*L):
            j = i+d if (i//d) % L < L-1 else i-(L-1)*d
            edges.append((i, j))
    adj = {frozenset(p) for p in edges}
    assert len(adj) == 3*V
    q = [Counter({0: 1})]
    g = [[1]]
    for r in range(1, order+1):
        cnt = Counter()
        for subset in combinations(range(1, V), r-1):
            e = sum(frozenset(pair) in adj for pair in combinations((0,)+subset, 2))
            cnt[3*r-e] += 1
        assert all((V*a) % r == 0 for a in cnt.values())
        q.append(Counter({k: V*a//r for k, a in cnt.items()}))
        # -tQ'(t)/V = Q(t) sum_{j>=1} g_j t^j
        coeff = [-cnt[k] for k in range(3*r+1)]
        for j in range(1, r):
            for k, a in q[r-j].items():
                for l, b in enumerate(g[j]):
                    coeff[k+l] -= a*b
        g.append(coeff)
    return g


if __name__ == "__main__":
    assert __debug__
    g = cubic()
    for i, a in enumerate(g):
        print("g", i, "in increasing powers of y:", *a)
    for L in (3, 4, 5):
        limit = min(4, L)
        t = torus(L, limit)
        assert t[:L] == g[:min(L, limit+1)]
        if limit == L:
            assert t[L] != g[L]
        print("periodic", L, "matched through", min(L-1, limit),
              "winding detected at "+str(L) if limit == L else "higher orders untested")
    print("all exact checks passed")
