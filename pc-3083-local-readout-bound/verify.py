"""Finite exact checks, independent of external libraries (Python 3.9+)."""
from itertools import product
from fractions import Fraction as F


def commute(p, q, n):
    x = ((p >> n) & q) ^ ((q >> n) & p)
    return bin(x).count("1") % 2 == 0


def stabilizer_spaces(n):
    # All isotropic binary Pauli subspaces, ignoring stabilizer signs.
    level = {frozenset([0])}
    for size in range(n + 1):
        yield from level
        if size == n:
            return
        next_level = set()
        for space in level:
            for p in range(1, 1 << (2*n)):
                if min(p ^ s for s in space) != p:
                    continue
                if all(commute(p, s, n) for s in space):
                    next_level.add(space.union(p ^ s for s in space))
        level = next_level


def check_intervals(n):
    def mask(a, b):
        m = (1 << b) - (1 << a)
        return m + (m << n)
    full = mask(0, n)
    strips = {(a, c): [p for p in range(full+1) if not p & ~mask(a, c)]
              for a in range(1, n) for c in range(a+1, n+1)}
    count = intervals = shared = 0
    for S in stabilizer_spaces(n):
        count += 1

        def local_size(region):
            return sum(not (p & ~region) for p in S)

        def logical_count(j):
            # Commuting constraints on A have rank dim(S) - dim(S on complement).
            A = mask(0, j)
            top = (1 << (2*j))*local_size(full ^ A)
            bottom = len(S)*local_size(A)
            assert top % bottom == 0
            return top // bottom

        chain = [logical_count(j) for j in range(n+1)]
        s = n - (len(S).bit_length()-1)
        assert chain[0] == 1 and chain[-1] == 4**s
        assert chain == sorted(chain)
        assert len(set(chain)) <= 2*s+1
        for (a, c), labels in strips.items():
            if chain[a] != chain[c]:
                continue
            intervals += 1
            B = mask(a,c)
            G = [p for p in labels if all(commute(p, u, n) for u in S)]
            assert all(commute(p, q, n) for p in G for q in G)
            # The restriction of a stabilizer may itself anticommute with
            # another stabilizer (e.g. a single X of an XX/ZZ Bell pair).
            partners = {u & B for u in S if not u & ~mask(0,c)}
            assert set(G) <= partners
            for p in G:
                assert any((p ^ u) & ~mask(0,a) == 0 for u in S)
            sectors = len(G) // local_size(B)
            assert sectors * local_size(mask(0,a)) <= 2**a
            shared += int(sectors > 1)
    return count, intervals, shared


def check_sums():
    # Consecutive disjoint strips sharing boundaries. Test the suffix
    # inequalities, then the exponent bound as an integer power inequality.
    total = admissible = 0
    for m in range(1, 7):
        for R in product(range(1, 6), repeat=m+1):
            total += 1
            acc = F(0)
            for i in reversed(range(m)):
                acc += F(1, R[i] * R[i+1])
                if acc > R[i]:
                    break
            else:
                prod = 1
                for i in range(m):
                    prod *= R[i] * R[i+1]
                assert 2**m * prod**2 >= (m+1)**m
                admissible += 1
    return total, admissible


def check_supports():
    # Rank-one measurements whose compressions are unsharp effects.
    # |phi> = sum_i |i,i>/sqrt(r). Each local space has an extra null
    # direction. A rank-one projector onto |i> + l |null> costs arbitrarily
    # little on |phi>. Compressing first restores charge 1/r.
    def dot(a, b):
        return sum(x*y for x,y in zip(a,b))

    tests = 0
    for r in range(2, 9):
        for u in range(1, 7):
            for v in range(1, 7):
                for i, j in product(range(r), repeat=2):
                    a = [int(t == i) for t in range(r)] + [u]
                    b = [int(t == j) for t in range(r)] + [v]
                    ca, cb = a[:-1], b[:-1]
                    px = F(dot(ca,ca), r*dot(a,a))
                    py = F(dot(cb,cb), r*dot(b,b))
                    joint = F(dot(ca,cb)**2, r*dot(a,a)*dot(b,b))
                    rounded = F(dot(ca,cb)**2, r*dot(ca,ca)*dot(cb,cb))
                    assert 0 < px < F(1,r) and 0 < py < F(1,r)
                    assert (joint == 0) == (rounded == 0) == (i != j)
                    if joint == 0:
                        assert F(2,r) <= 1
                    tests += 1
    return tests


if __name__ == "__main__":
    for n, expected in ((3,514), (4,19381)):
        counts = check_intervals(n)
        assert counts[0] == expected, counts
        print(n, "qubits (isotropic spaces, constant intervals, multi-sector intervals):", counts)
    print("Cut-rank lists (tested, satisfying suffix bounds):", check_sums())
    print("Local-support compression examples:", check_supports())
    print("Finite checks only. No preparation circuit or official checker score is claimed.")
