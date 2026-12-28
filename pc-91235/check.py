"""Exact finite audit of the stopped reference comparison in Section 2."""
from itertools import product
from fractions import Fraction as Q


def audit(k, depth):
    # k denotes the number of ordinary letters, letter k is the default
    letters = tuple(range(k + 1))
    prefixes = [w for j in range(depth) for w in product(letters, repeat=j)]
    words = list(product(letters, repeat=depth))
    pre = prefixes[1:]
    runs = hits = stopped = ties = coupling = 0
    for assignment in product(range(k), repeat=len(pre)):
        tree = dict(zip(pre, assignment))
        paths = []
        for w in words:
            moves = [1 if w[j] == tree[w[:j]] else -1 for j in range(1, depth)]
            prefix = [sum(moves[:j]) for j in range(depth)]
            # Reflected walk with initial score u ends at
            # sum(moves) - min(-u,min(prefix)).
            paths.append((w[0], prefix[-1], min(prefix)))

        def run(s, winner, ref, strategy):
            marked, tape = set(), []
            order = list(range(len(paths)))
            while order:
                j = order.pop((strategy + sum((t + 2) * (v + 1)
                                                for t, v in enumerate(tape))) % len(order))
                a, total, low = paths[j]
                good = winner == a
                tape.append(total - min(-int(good), low))
                if ref:
                    if a < k and s + 1 + low > 0:
                        marked.add(a)
                    if 2 * len(marked) == k or s - 1 + low > 0:
                        break
                elif s + (1 if good else -1) + low > 0:
                    return len(tape), good, tape
            return len(tape), (len(marked) if ref else False), tape

        for s in range(1, depth + 2):
            for strategy in (0, 1, k + 2):
                d, b, ref = run(s, None, True, strategy)
                true = [run(s, win, False, strategy) for win in range(k)]
                q = sum(a for a, _, _ in true)
                h = sum(int(v) for _, v, _ in true)
                assert k * d <= 2 * q
                assert h <= 2 * b
                for j in range(d):
                    assert sum(len(tape) > j and tape[:j] == ref[:j]
                               for _, _, tape in true) >= k // 2
                    coupling += 1
                runs += 1
                hits += h
                stopped += q
                ties += (h == 2*b and h > 0)
    print("stopping", k, depth, "reference runs", runs, "winner first hits", hits,
          "paid probes", stopped, "prefix checks", coupling, "positive tight caps", ties)


def constant(m):
    k = 1 << m
    # All allowed winning probabilities, using the bit plateaus.
    lo = (1 - Q(4, m*m))**m / k
    assert lo > 0
    factor = (1 + 1/(lo*k*k))**m
    a = [Q(0)] + [Q(1)]*(m+1)
    for _ in range(m):
        a = [Q(0)] + [a[j-1]+Q(4,k)*a[j+1] for j in range(1, len(a)-1)]
    assert a[1] <= Q(5**m, k**((m+1)//2))
    assert factor < Q(11, 10)
    print("depth", m, "all-win lower fraction exceeds 10/11, recurrence verified")


if __name__ == "__main__":
    assert __debug__
    for params in [(2, 3), (4, 2)]:
        audit(*params)
    for m in (12, 32, 64):
        constant(m)
