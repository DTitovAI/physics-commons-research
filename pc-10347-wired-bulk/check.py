"""Exact tests for the wired response and return bound. Run with assertions on."""
from fractions import Fraction as F
from itertools import product

assert __debug__


def solve(A, B):
    """Exact elimination for several right hand sides."""
    n = len(A)
    m = [[F(t) for t in a+b] for a, b in zip(A, B)]
    for j in range(n):
        r = next(i for i in range(j, n) if m[i][j])
        m[j], m[r] = m[r], m[j]
        d = m[j][j]
        m[j] = [x/d for x in m[j]]
        for i in range(n):
            c = m[i][j]
            if i != j and c:
                m[i] = [x-c*y for x, y in zip(m[i], m[j])]
    return [r[n:] for r in m]


def absorption(start, moves, terminal):
    """Solve backward equations for all reachable states."""
    seq = list(dict.fromkeys(start))
    seen = set(seq)
    edges = {}
    for s in seq:
        if terminal(s) is not None:
            continue
        edges[s] = list(moves(s))
        for q, u in edges[s]:
            if q and u not in seen:
                seen.add(u)
                seq.append(u)
    ids = {s: i for i, s in enumerate(edges)}
    n = len(ids)
    rhs_size = len(next(terminal(s) for s in seq if s not in ids))
    A = [[F(i == j) for j in range(n)] for i in range(n)]
    B = [[F() for _ in range(rhs_size)] for i in range(n)]
    for s, row in edges.items():
        for q, u in row:
            if not q:
                continue
            if u in ids:
                A[ids[s]][ids[u]] -= q
            else:
                B[ids[s]] = [x+q*y for x, y in zip(B[ids[s]], terminal(u))]
    vals = dict(zip(ids, solve(A, B)))
    return [vals[s] if s in ids else terminal(s) for s in start]


def jump(s, i, j):
    u = list(s)
    u[i] -= 1
    if j is not None:
        u[j] = abs(u[j])+1
    return tuple(u)


def sleep(s, i):
    assert s[i] == 1
    return s[:i]+(-1,)+s[i+1:]


def physical(s, neighbors, rates):
    # Positive integers are active counts, -1 denotes one sleeper.
    total = sum(k+(rates[i] if k == 1 else 0) for i, k in enumerate(s) if k > 0)
    for i, k in enumerate(s):
        if k <= 0:
            continue
        if k == 1 and rates[i]:
            yield F(rates[i], total), sleep(s, i)
        for j in neighbors[i]:
            yield F(k, len(neighbors[i]))/total, jump(s, i, j)


def line(n):
    return [[j if 0 <= j < n else None for j in (i-1, i+1)] for i in range(n)]


def physical_law(G, rates, drive=False):
    n = len(G)
    stable = list(product((0, -1), repeat=n))
    def terminal(s):
        return [int(s == t) for t in stable] if max(s) <= 0 else None
    starts = [(1,)*n]
    if drive:
        for s in stable:
            for x in range(n):
                starts.append(s[:x]+(abs(s[x])+1,)+s[x+1:])
    laws = absorption(starts, lambda s: physical(s, G, rates), terminal)
    pi = laws[0]
    assert sum(pi) == 1 and min(pi) >= 0
    if drive:
        for x in range(n):
            for j in range(len(stable)):
                assert pi[j] == sum(pi[i]*laws[1+i*n+x][j] for i in range(len(stable)))
    return dict(zip(stable, pi))


def disabled(G, x, b, tail):
    # Evaluate E[b_x^K] and E[1_{M_* < m} b_x^{K_m}] by marking jumps.
    def moves(s):
        active = [i for i, k in enumerate(s) if k > 0]
        i = next((i for i in active if i != x), x)
        trial = i == x and s[x] == 1
        mark = F(1)
        if trial and (tail is None or sum(map(abs, s)) >= tail):
            mark = b
        law = F(1, 2) if i != x and s[i] == 1 else F(1)
        if law < 1:
            yield 1-law, sleep(s, i)
        for j in G[i]:
            yield law*mark/len(G[i]), jump(s, i, j)
    def terminal(s):
        if max(s) <= 0:
            assert s[x] == 0
            return [int(tail is None or sum(map(abs, s)) < tail)]
    return 1-absorption([(1,)*len(G)], moves, terminal)[0][0]


def bound(G, x, rate):
    n = len(G)
    b = 1/(1+F(rate))
    A = [[F(i == j) for j in range(n)] for i in range(n)]
    for i in range(n):
        if i != x:
            for j in G[i]:
                if j is not None:
                    A[i][j] -= b/len(G[i])
    h = {i: v[0] for i, v in enumerate(solve(A, [[int(i == x)] for i in range(n)]))}
    h[None] = F()
    f = b*sum(h[j] for j in G[x])/len(G[x])
    d = (1-b)*sum(h[j]*(1-h[j]) for j in G[x])/len(G[x])
    return (1-b)/(1-f), (1-b)*(1+d)/(1-f)


def main():
    tests = 0
    for n in (1, 2, 3):
        G = line(n)
        for x in range((n+1)//2):
            last = [F() for _ in range(n+1)]
            for theta in map(F, (0, F(1,3), 1, 3)):
                rates = [F(1)]*n
                rates[x] = theta
                law = physical_law(G, rates, drive=(theta == 1))
                vals = [sum(p for s, p in law.items() if s[x] == -1)]
                vals += [sum(p for s, p in law.items() if s.count(-1) >= m)
                         for m in range(1, n+1)]
                for i, tail in enumerate([None]+list(range(1, n+1))):
                    assert vals[i] == disabled(G, x, 1/(1+theta), tail)
                    assert vals[i] >= last[i]
                    tests += 1
                last = vals
                if theta == 1:
                    lo, hi = bound(G, x, theta)
                    assert lo <= hi <= vals[0]
                    print('length', n, 'site', x, 'lone', lo, 'retry', hi,
                          'true', vals[0], 'stationarity under each drive OK')
    print('exact site and count identities tested', tests)
    for rate in [F(1,5), F(1), F(7)]:
        G = [[1,2,None,None],[0,None,None,None],[0,None,None,None]]
        law = physical_law(G, [rate]*3)
        for i in range(3):
            lo, hi = bound(G, i, rate)
            true = sum(p for s,p in law.items() if s[i] == -1)
            assert lo < hi <= true
        print('two-dimensional L shape, sleep rate', rate, 'all sites OK')


if __name__ == '__main__':
    main()
