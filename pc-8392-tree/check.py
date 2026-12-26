"""Finite stress tests only. Python 3 with assertions, no outside packages."""
from itertools import combinations, product

DIRS = ((1, 0), (0, 1), (-1, 0), (0, -1))


def finite_lifts(gaps):
    # Lift each component of the selected graph on a period torus to Z^2.
    # Conflicting lifts detect an infinite component, not a contractible cycle.
    a, b, c, d = gaps
    n = sum(gaps)
    P = 2*n
    increments = ((b, -a, d, -c), (-d, c, -b, a))
    def phase(i, j):
        # Direct diagonal coordinates from the reference even vertex.
        e = (i+j) % 2
        return ((i-e+j)//2*(b+c) + (i-e-j)//2*(b+a) + e*b) % n
    nodes = list(product(range(P), repeat=2))
    nbrs = {}
    for i, j in nodes:
        adj = []
        for (di, dj), t in zip(DIRS, increments[(i+j) % 2]):
            q = ((i+di) % P, (j+dj) % P)
            assert (phase(*q)-phase(i, j)-t) % n == 0
            adj.append((q, di, dj))
        nbrs[i, j] = adj
    result = [0, 0, 0]
    for start in range(n):
        levels = [(phase(*q)-start) % n for q in nodes]
        for length in range(1, n+1):
            result[0] += 1
            active = {q for q, z in zip(nodes, levels) if z < length}
            unseen = set(active)
            while unseen:
                root = unseen.pop()
                lifts, queue = {root: root}, [root]
                infinite, degree = False, 0
                for q in queue:
                    x, y = lifts[q]
                    for to, di, dj in nbrs[q]:
                        if to not in active:
                            continue
                        degree += 1
                        pos = x+di, y+dj
                        if to in lifts:
                            infinite |= lifts[to] != pos
                        else:
                            lifts[to] = pos
                            unseen.remove(to)
                            queue.append(to)
                result[1+int(infinite)] += 1
                if not infinite:
                    assert length-1 < n-max(gaps)
                    assert degree == 2*(len(lifts)-1), (gaps, start, length)
    return result


def ordered_test(p, q):
    # All consecutive increasing matchings between small rows, with distinct labels.
    # Try to find a cyclic connected graph with balanced walks by integrating unit vectors.
    choices = [tuple((i+t, p+j+t) for t in range(h))
               for h in range(1, min(p, q)+1)
               for i in range(p-h+1) for j in range(q-h+1)]
    tested = 0
    for r in range(1, 5):
        for matchings in combinations(choices, r):
            if sum(map(len, matchings)) < p+q:
                continue
            adj = [[] for _ in range(p+q)]
            for k, pairs in enumerate(matchings):
                for u, v in pairs:
                    adj[u].append((v, k, 1))
                    adj[v].append((u, k, -1))
            pos = {0: (0,)*r}
            queue, ok = [0], True
            for u in queue:
                for v, k, sign in adj[u]:
                    t = list(pos[u])
                    t[k] += sign
                    if v not in pos:
                        pos[v] = tuple(t)
                        queue.append(v)
                    elif pos[v] != tuple(t):
                        ok = False
            if len(pos) == p+q:
                tested += 1
                assert not ok
    return tested


if __name__ == '__main__':
    assert __debug__
    print("cyclic connected labeled graphs challenged:",
          sum(ordered_test(p, q) for p in range(1, 5) for q in range(1, 5)))
    cases = []
    for n in range(4, 11):
        for i, j, k in combinations(range(1, n), 3):
            cases.append(finite_lifts((i, j-i, k-j, n-k)))
    print("ordered shapes, arc selections, finite and infinite component classes:",
          len(cases), *map(sum, zip(*cases)))
    print("all finite lifts were trees, with no finite lift in the wide regime")
