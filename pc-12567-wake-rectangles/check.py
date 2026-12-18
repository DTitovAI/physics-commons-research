"""Exact finite tests for external records and the wake-chain comparison."""
from fractions import Fraction as F
from itertools import product, combinations, combinations_with_replacement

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


def insert(s, i):
    return s[:i]+(abs(s[i])+1,)+s[i+1:]


def last_call(d, lam):
    """Only a specific next directed external jump is allowed at each stage.
    Missing probability mass is killed, never renormalized. The values are
    joint probabilities of that record and each terminal side.
    """
    a, b = lam/(1+lam), F(1, 2*d)/(1+lam)
    c = (min(a, b)/2)**7
    cases, low = 0, F(1)
    for j in range(3):
        for record in product(range(2), repeat=j):
            start = []
            for s in product((0, -1), repeat=2):
                if sum(s) == -j:
                    start.extend((insert(s, i), 0) for i in range(2))

            def step(z):
                state, t = z
                k = sum(x > 0 for x in state)
                for i, x in enumerate(state):
                    if x > 0:
                        yield a/k, (sleep(state, i) if x == 1 else state, t)
                        yield b/k, (jump(state, i, 1-i), t)
                        if t < j and record[t] == i:
                            yield b/k, (jump(state, i, None), t+1)

            def terminal(z):
                state, t = z
                if max(state) <= 0:
                    return [int(t == j and state[i] == -1) for i in range(2)]

            for row in absorption(start, step, terminal):
                assert sum(row) <= 1 and min(row) >= c
                low = min(low, *row)
                cases += 1
    assert cases == 18
    print("last call", d, str(lam), "histories", cases,
          "min joint %.8g, guaranteed %.8g" % (low, c))
    return cases


def neighbors(d, L):
    pts = list(product(range(L), repeat=d))
    return [[pts.index(p[:j]+((p[j]+h) % L,)+p[j+1:])
             for j in range(d) for h in [-1, 1]] for p in pts]


def finite(d, L, lam, pairs):
    adj = neighbors(d, L)
    n = len(adj)
    blocks = list(range(n))
    for i, j in pairs:
        assert j in adj[i] and blocks[j] == j and blocks[i] == i
        blocks[j] = i
    assert len(set(blocks)) == n-len(pairs)
    places = list(combinations_with_replacement(range(n), 2))
    sets = list(combinations(range(n), 2))
    starts = [insert(insert((0,)*n, i), j) for i, j in places]
    rates = [lam]*n

    def terminal(s):
        if max(s) <= 0:
            return [int(s[i] == s[j] == -1) for i, j in sets]

    exact = absorption(starts, lambda s: physical(s, adj, rates), terminal)
    assert all(sum(row) == 1 for row in exact)

    def deliver(s, q):
        if q and max(s) <= 0:
            return insert(s, q[0]), q[1:]
        return s, q

    def fifo(z):
        s, q = z
        live = [i for i in range(n) if s[i] > 0]
        assert len({blocks[i] for i in live}) == 1
        for i in live:
            w = F(1, len(live))/(1+lam)
            yield lam*w, deliver(sleep(s, i) if s[i] == 1 else s, q)
            for j in adj[i]:
                internal = blocks[i] == blocks[j]
                u = jump(s, i, j if internal else None)
                yield w/(2*d), deliver(u, q if internal else q+(j,))

    queued = absorption([deliver((0,)*n, p) for p in places], fifo,
                        lambda z: terminal(z[0]) if not z[1] else None)
    assert exact == queued
    print("FIFO = physical, d", d, "L", L, "input laws", len(starts),
          "output sets", len(sets), "matching", pairs)

    K = [exact[places.index(p)] for p in sets]
    r = len(K)
    A = [[K[i][j]-(i == j) for i in range(r)] for j in range(r-1)]+[[1]*r]
    pi = [w for w, in solve(A, [[0]]*(r-1)+[[1]])]
    assert min(pi) > 0 and sum(pi) == 1
    assert all(sum(w*row[j] for w, row in zip(pi, K)) == pi[j] for j in range(r))
    free = [sum((1+(a != b))*row[j] for (a,b),row in zip(places, exact))/(n*n)
            for j in range(r)]
    rho = F(2,n)
    c = (min(lam, F(1,2*d))/(2*(1+lam)))**7
    kappa = c*(1-c)
    for name, law in [('wake',pi),('free',free)]:
        assert sum(law) == 1
        D = {sum(w for w, s in zip(law,sets) if (i in s) != (j in s))
             for i in range(n) for j in adj[i]}
        assert len(D) == 1
        D = D.pop()
        # All subsets of this torus, with exactly the matching above.
        for mask in range(1, 1 << n):
            h = [mask >> i & 1 for i in range(n)]
            v = sum(w*(h[i]+h[j]-sum(h)*rho)**2 for w,(i,j) in zip(law,sets))
            assert v >= kappa*D*sum((h[i]-h[j])**2 for i,j in pairs)
        print(name, "neighbor disagreement", D, "subset bounds", (1 << n)-1)


if __name__ == "__main__":
    total = sum(last_call(d, lam) for d in [1, 2, 3]
                for lam in [F(1,3), F(1), F(3)])
    print("last calls", total, "joint bounds", 2*total)
    finite(1, 4, F(3,2), [(0,1), (2,3)])
    finite(2, 3, F(1), [(0,6), (1,7), (2,8)])
