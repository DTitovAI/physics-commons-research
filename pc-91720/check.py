"""Local finite checks for PC-91720. Python 3.9+, standard library."""
from itertools import combinations, permutations
from fractions import Fraction as F
from math import factorial, comb
from collections import Counter

def edge(x, y):
    return (x, y) if x < y else (y, x)

def initial(x, y):
    return bin(x ^ y).count("1") == 1

# Encode only the shape, each coordinate flip or the index of a finished edge.
def encode(n, parents, start, end):
    slots = {}
    def walk(x, y):
        e = edge(x, y)
        if initial(x, y):
            return (x ^ y).bit_length() - 1
        if e in slots:
            return n + slots[e]
        slots[e] = len(slots)
        z = parents[e]
        return (walk(x, z), walk(z, y))
    code = walk(start, end)
    return code, slots

def check_record(n, parents, x, y):
    code, slots = encode(n, parents, x, y)
    result = []
    def visit(current, tree):
        if type(tree) is int:
            if tree < n:
                return current ^ (1 << tree)
            a, b = result[tree - n]  # a pending reference would fail here
            assert current in (a, b)
            return a ^ b ^ current
        i = len(result)
        result.append(None)
        z = visit(current, tree[0])
        end = visit(z, tree[1])
        result[i] = edge(current, end)
        assert parents[result[i]] == z
        return end
    assert visit(x, code) == y
    assert result == list(slots) and bin(x ^ y).count("1") <= len(slots) + 1
    return code

# A triangle derivation using the same diagonal in both directions.
# In this legal certificate the final edge also admits a faster derivation.
assert check_record(4, {(0,3):1, (0,7):3, (0,11):3, (7,11):0}, 7, 11) == (
    (2,(1,0)), (6,3))
print("Shared diagonal and reversed reference OK")

def cubes():
    pairs = list(combinations(range(8), 2))
    base = {e for e in pairs if initial(*e)}
    extra = [e for e in pairs if e not in base]
    total = long_edges = saturated = 0
    for mask in range(1 << len(extra)):
        pending = {e for i, e in enumerate(extra) if mask >> i & 1}
        taken = base.copy()
        parents = {}
        while pending:
            added = {}
            for x,y in pending:
                for w in range(8):
                    if edge(x,w) in taken and edge(y,w) in taken:
                        added[x,y] = w
                        break
            if not added:
                break
            taken.update(added)
            pending.difference_update(added)
            parents.update(added)
        saturated += not pending
        for x,y in parents:
            check_record(3, parents, x, y)
            total += 1
            long_edges += (x ^ y) == 7
    assert 0 < long_edges < total and 0 < saturated < 2**16
    print("Q3:", 1 << len(extra), "masks,", saturated, "saturate,",
          total, "decoded witnesses,", long_edges, "antipodal")
cubes()

# Distribution of coincidences of a random path with the identity path.
# r common levels selected in the expansion, internal endpoints excluded.
def moments():
    for d in range(1, 10):
        hist = Counter()
        for pi in permutations(range(d)):
            mask = j = 0
            for level, i in enumerate(pi[:-1], 1):
                mask |= 1 << i
                j += mask == (1 << level) - 1
            hist[j] += 1
        for r in range(d):
            observed = sum(count * comb(j,r) for j,count in hist.items())
            predicted = 0
            for cuts in combinations(range(1,d), r):
                term, prev = 1, 0
                for h in cuts + (d,):
                    term *= factorial(h-prev)
                    prev = h
                predicted += term
            assert observed == predicted <= 4**r * factorial(d-r)
    print("Shortest paths: subset expansion and factorial bound through dimension 9 OK")
moments()

# Try every choice of roots for two trials in dimension six.
for x,y in combinations(range(64), 2):
    xs, ys = set(), set()
    for i in range(2):
        a, b = x ^ (1 << i), y ^ (4 << i)
        s = {z for z in range(64) if (z ^ a) & 3 == 0}
        t = {z for z in range(64) if (z ^ b) & 12 == 0}
        assert not xs & s and not ys & t
        assert x not in s and y not in t and len(s & t) == 4
        xs.update(s)
        ys.update(t)
print("Q6: disjoint tagged slices for all 2016 unordered root pairs OK")
assert 2 * 12 * F(1,100) < 1
r = F(288, 2**20)
assert 4*r/(1-r) < F(1,256) and 4**3 < 2**8
print("Exponential margins OK")
