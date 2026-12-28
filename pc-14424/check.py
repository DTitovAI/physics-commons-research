"""Finite congruence check for PC-14424. Standard Python >=3.9. Run without -O."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product
from math import comb, factorial, prod

if not __debug__:
    raise SystemExit("Assertions are required.")


def ones(x):
    return bin(x).count("1")


def val(x):
    assert x
    return (x & -x).bit_length() - 1


def vf(x):
    return x - ones(x)


def symmetry(items):
    return prod(factorial(k) for k in Counter(items).values())


def shapes(q):
    for b in range(3, q-1):
        for t in combinations_with_replacement(range(3, 9), b):
            s = sum(t)
            D = ones(s-1) + sum(vf(i-1) for i in t)
            if D < q:
                assert s <= 4*(q-2)
                assert q - (s-1).bit_length() + 1 >= q-D
                den = factorial(s-1)*prod(t)*symmetry(t)
                m = q+val(den)-(s-1)
                assert m == q-D+val(symmetry(t))+sum(map(vf, t))
                unit = (-1)**(b+s-1)*pow(den >> val(den), -1, 1 << m)
                yield t, m, unit


# Base-32 digits count the blocks with each support. No carry is possible.
def masks(code):
    while code:
        i = val(code)//5
        yield i
        code -= 1 << (5*i)


def weighted_partitions(t, m, low):
    """Row partitions of the labelled slots, with an extra 2^low per small support."""
    @lru_cache(None)
    def poly(r, budget):
        total = sum(r)
        if total == 0:
            return {0: 1}
        if total > 4*(budget-1):
            return {}
        # Distinguish one slot from a least populated nonempty colour.
        i = min((j for j in range(len(t)) if r[j]), key=r.__getitem__)
        others = tuple(x-int(j == i) for j, x in enumerate(r))
        moves = []
        for j, x in enumerate(others):
            moves.append([(x-k, (1 << j) if k or j == i else 0, comb(x, k))
                          for k in range(x+1)])
        coeff = defaultdict(int)
        for choice in product(*moves):
            rest, bits, ways = zip(*choice)
            h = total-sum(rest)
            mask = sum(bits)
            w = prod(ways)*factorial(h-1)
            if ones(mask) < 3:
                w <<= low
            remaining = budget-val(w)
            if remaining <= 0 or total-h > 4*(remaining-1):
                continue
            step = 1 << (5*mask)
            if h % 2 == 0:
                w = -w
            for a, y in poly(rest, remaining).items():
                coeff[a+step] += w*y
        mod = 1 << budget
        return {a: y % mod for a, y in coeff.items() if y % mod}
    ans = poly(t, m)
    poly.cache_clear()
    return ans


def low_columns(g):
    b, rows = g
    return sum(sum((x >> i) & 1 for x in rows) < 3 for i in range(b))


@lru_cache(None)
def changes(b):
    return [tuple(sum(1 << p[i] for i in range(b) if mask >> i & 1)
                  for mask in range(1 << b)) for p in permutations(range(b))]


def canon(g):
    b, rows = g
    return b, min(tuple(sorted(p[v] for v in rows)) for p in changes(b))


def aut(g):
    b, rows = g
    return symmetry(rows)*sum(tuple(sorted(p[v] for v in rows)) == rows
                              for p in changes(b))


@lru_cache(None)
def partitions(n):
    # Blocks are tuples of vertex indices. Store the product of Mobius factors.
    if not n:
        return [((), 1)]
    out = []
    for blocks, m in partitions(n-1):
        out.append((blocks+((n-1,),), m))
        for j, u in enumerate(blocks):
            v = blocks[:j]+(u+(n-1,),)+blocks[j+1:]
            out.append((v, -m*len(u)))
    return out


def collapse(rows, P, S):
    out = []
    for row in P:
        x = 0
        for j in row:
            x |= rows[j]
        out.append(sum(1 << i for i, y in enumerate(S) if x & y))
    return (len(S), tuple(sorted(out)))


def injective(data, low, bits):
    # Eliminate largest graphs first. A quotient with a small nonzero
    # degree has a homomorphism count divisible by 2^low.
    assert bits <= low
    remainder = {}
    d = defaultdict(int, data)
    mod = 1 << bits
    while d:
        g = max(d, key=lambda h: len(h[1])+h[0])
        c = d.pop(g) % mod
        if not c:
            continue
        z = c*aut(g) % mod
        if z:
            remainder[g] = z
        b, rows = g
        for P, a in partitions(len(rows)):
            if len(P) < 3:
                continue
            for Q, e in partitions(b):
                if len(Q) < 3 or len(P)+len(Q) == b+len(rows):
                    continue
                S = [sum(1 << i for i in block) for block in Q]
                h = collapse(rows, P, S)
                if min(map(ones, h[1])) < 3 or low_columns(h):
                    continue
                d[canon(h)] -= c*a*e
    return remainder


def verify(q):
    cases = list(shapes(q))
    top = max(m for t, m, unit in cases)
    low = q-2
    data = defaultdict(int)
    count = 0
    for t, m, unit in cases:
        # The denominator is cleared at the common scale 2^(top-q).
        for code, value in weighted_partitions(t, m, low).items():
            rows = tuple(masks(code))
            g = (len(t), rows)
            small = sum(ones(x) < 3 for x in rows)
            assert val(value) >= low*small
            extra = max(0, low_columns(g)-small)
            if val(value)+low*extra >= m:
                continue
            assert small == 0 and extra == 0
            data[canon(g)] += value*unit << (top-m)
            count += 1
    nonzero = {g: x % (1 << top) for g, x in data.items() if x % (1 << top)}
    common = min(map(val, nonzero.values()), default=top)
    bits = top-common
    table = {g: x >> common for g, x in nonzero.items()}
    rem = injective(table, low, bits)
    print(q, len(cases), top, count, len(table), bits, sorted(rem.items()))
    if q == 9:
        assert bits == 4 and rem == {(3, (7, 7, 7)): 8, (4, (7, 11, 13, 14)): 8}
        for graph, c in sorted(table.items()):
            print("  hom", graph, c)
    else:
        assert not rem


if __name__ == "__main__":
    print("q patterns max_m retained hom bits injective_orbit_coefficients")
    for precision in range(5, 10):
        verify(precision)
