"""Saturating graph construction for integral inequalities with one extra RHS term.

All terminal masks use low bits for parties, followed by the purifier.
No external data. Python 3.10+.
"""
from collections import Counter


def labels(n, side):
    return [sum(1 << j for j, s in enumerate(side) if s >> i & 1)
            for i in range(n + 1)]


def check_map(n, left, right, f):
    """Check the entire Hamming cube, including the prescribed terminal labels."""
    x, y = labels(n, left), labels(n, right)
    assert len(set(x)) == n + 1 and len(right) == len(left) + 1
    assert len(f) == 1 << len(left)
    for u, v in zip(x, y):
        assert f[u] == v
        assert all((u ^ w).bit_count() == (v ^ z).bit_count() for w, z in zip(x, y))
    for a, t in enumerate(f):
        assert 0 <= t < 1 << len(right)
        for j in range(len(left)):
            if not a >> j & 1:
                assert (t ^ f[a | 1 << j]).bit_count() <= 1


def weights(n, left, right):
    """Enumerate a basis via Boolean monomials in a convenient purification.

    First isolate the singleton coordinates with two-terminal stars. For
    every larger set S in the non-purifier coordinates the separation
    indicator at the purifier is exactly the monomial for S. Select all such
    saturating stars. Project subsequent indicators away from these pivots.
    Rank of the indicators modulo the linear coordinates is enough because
    each star differs from its indicator by a sum of pair vectors mod 2.
    """
    m = 1 << n
    coeff = Counter(left)
    coeff.subtract(right)
    assert all(v and 0 < s < m for s, v in coeff.items())
    # Exchange terminal 0 with the purifier to reduce the unresolved block.
    c = {(m - s if s & 1 else s): v for s, v in coeff.items()}
    tot = [0] * m
    for s, v in c.items():
        tot[s] = v
    for j in range(n):
        for s in range(m):
            if not s >> j & 1:
                tot[s] += tot[s | 1 << j]
    assert set(tot) == {-1, 0} and all(tot[1 << i] == 0 for i in range(n))
    def witness(s, p):
        w = [s >> i & 1 for i in range(n + 1)]
        assert not w[p]
        w[p] = max(1, s.bit_count() - 1)
        w[0], w[n] = w[n], w[0]
        return w
    result = [witness(s, n) for s in range(1, m) if tot[s] == 0]
    unresolved = sum(1 << s for s in range(1, m) if tot[s])
    # bit t of divisors[s] is 1 just when t is a submask of s
    divisors = [1]
    for j in range(n):
        divisors.extend([a | (a << (1 << j)) for a in divisors])
    basis = {}
    for p in range(n):
        v = 1 << p
        orient = [(i if not i & v else (2*m - 1) ^ i, b) for i, b in c.items()]
        for s in range(1, m):
            if s & v:
                continue
            for pt in (0, m):
                u = s | pt
                if u.bit_count() < 2 or sum(b for i,b in orient if i & u == u):
                    continue
                # p * product(1+x_i) and, if the purifier is absent,
                # the additional term (1+p) * product(x_i).
                h = divisors[s] << v
                if not pt:
                    h ^= (1 << s) | (1 << (s + v))
                h &= unresolved
                while h:
                    j = h.bit_length() - 1
                    if j not in basis:
                        basis[j] = h
                        result.append(witness(u, p))
                        break
                    h ^= basis[j]
        if len(result) == m-2:
            return result
    raise ValueError("The selected stars do not give the required rank")
