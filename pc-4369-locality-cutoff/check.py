"""Exact finite tests for the constructions. Run with Python 3 and assertions enabled."""
from fractions import Fraction as F
from itertools import product
from math import comb
from collections import defaultdict

assert __debug__
signs = (-1, 1)
words = list(product(signs, repeat=2))
one = list(product(words, repeat=2))  # (mask, relative word)
q = F(1, 4)


def leaves(n, mode):
    # A failure has a fixed dummy sign. Its redundant query is implicit.
    def visit(prefix, pending, done, state):
        if not prefix and not pending:
            yield tuple(sorted(done))
        elif prefix and (not pending or mode == 0 or (mode == 2 and state % 3)):
            i = prefix[state % len(prefix)]
            rest = [h for h in prefix if h != i]
            y = words[(state + 3*i) % 4]
            yield from visit(rest, pending, done+[(i, y, None, None)], 3*state+1)
            yield from visit(rest, pending+[(i, y)], done, 5*state+2)
        else:
            i, y = pending[state % len(pending)]
            rest = [a for a in pending if a[0] != i]
            j = (i + state) % 2
            for z in signs:
                yield from visit(prefix, rest, done+[(i, y, j, z)], 2*state+(z+1)//2)
    return list(visit(list(range(n)), [], [], 1+mode))


def test(n, mode, p, base):
    prior = list(product(one, repeat=n))
    size = len(prior)
    paths = leaves(n, mode)
    assert len(set(paths)) == len(paths) == 3**n
    zero = next(l for l in paths if all(j is None for i, y, j, z in l))
    cell = {l: [] for l in paths}
    hits = [0]*size
    for l in paths:
        for t, table in enumerate(prior):
            if all(((table[i][1] == y) == (j is not None)) and
                   (j is None or table[i][0][j] == z) for i, y, j, z in l):
                cell[l].append(t)
                hits[t] += 1
    assert set(hits) == {1}
    # Fourier basis on the actually observed Alice signs. One setting, or
    # the constant, per copy tests the entire joint law for every vector.
    def tensor(rows):
        out = [1]
        for row in rows:
            out = [a*b for a in out for b in row]
        return out
    def row(u, r):
        return [1, u[0], u[0]*r[0], u[1], u[1]*r[1]]
    moments = [tensor(row(*x) for x in t) for t in prior]
    def expected(l):
        rows = []
        for i, y, j, z in l:
            w = [1, 0, 0, 0, 0]
            if j is not None:
                w[1+2*j:3+2*j] = [z, z*y[j]]
            rows.append(w)
        return tensor(rows)
    def mass(s, p):
        return (p/2)**s * (1-p)**(n-s)
    left = [F(1, size)]*size
    masks = defaultdict(set)
    for l in paths:
        if l == zero:
            continue
        active = [(i, y, j, z) for i, y, j, z in l if j is not None]
        s = len(active)
        assert F(len(cell[l]), size) == mass(s, q)
        keep = min(mass(s, p), mass(s, q)) if base else 0
        want = expected(l)
        got = F()
        def allocate(entries, value):
            assert entries and value >= 0
            totals = [0]*len(want)
            for t in entries:
                left[t] -= value/len(entries)
                for a, x in enumerate(moments[t]):
                    totals[a] += x
            assert totals == [len(entries)*a for a in want]
            return value
        if keep:
            got += allocate(cell[l], keep)
        if mass(s, p) > keep:
            entries = []
            key = tuple(i for i, y, j, z in active)
            for t in cell[zero] if base else range(size):
                if all(prior[t][i][1][j] == y[j] and prior[t][i][0][j] == z
                       for i, y, j, z in active):
                    assert t not in masks[key]
                    masks[key].add(t)
                    entries.append(t)
            if base:
                assert len(entries)*6**s >= len(cell[zero])
            got += allocate(entries, mass(s, p)-keep)
        assert got == mass(s, p)
    assert min(left) >= 0 and sum(left) == mass(0, p)
    by_weight = defaultdict(list)
    for t, weight in enumerate(left):
        if weight:
            by_weight[weight].append(t)
    total = [F()]*5**n
    for weight, group in by_weight.items():
        for i, col in enumerate(zip(*(moments[t] for t in group))):
            total[i] += weight*sum(col)
    assert total == [mass(0, p)*a for a in expected(zero)]
    return len(paths)*5**n


def hall():
    # All possible assignments of a coordinate and sign on each successful
    # factor of the two-copy rectangles. This includes incompatible trees.
    options = list(product(range(2), signs))
    sets = list(product(words, repeat=2))
    count = 0
    for a, b, c, d in product(options, repeat=4):
        def half(h, opt):
            return {i for i, w in enumerate(sets) if w[h][opt[0]] == opt[1]}
        rect = [set(range(16)), half(0, a), half(1, b), half(0, c) & half(1, d)]
        for mask in range(16):
            union = set().union(*(rect[i] for i in range(4) if mask >> i & 1))
            assert len(union) >= 4*bin(mask).count('1')
            count += 1
    return count


def feedback_menu():
    # k=3, m=2, three copies. All eight flag sets with two allowed
    # indices per active copy. The menu depends on the complete flag set.
    sets = list(product(signs, repeat=3))
    pi = list(product(sets, repeat=3))
    masks = list(product(signs, repeat=9))
    rect = []
    probs = []
    checks = 0
    for S in range(8):
        active = [i for i in range(3) if S >> i & 1]
        menu = {i: [(i+S+a) % 3 for a in range(2)] for i in active}
        y = {i: sets[(3*i+S) % 8] for i in active}
        rect.append({t for t, r in enumerate(pi)
                     if all(r[i][j] == y[i][j] for i in active for j in menu[i])})
        probs.append(F(3**(3-len(active)), 64))
        # Read masks adaptively at the menu index selected by the last sign.
        paths = defaultdict(list)
        for mask in masks:
            z, path = 1, []
            for i in active:
                j = menu[i][int(z == 1)]
                z = mask[3*i+j]
                path.append((i,j,z))
            paths[tuple(path)].append(mask)
        assert len(paths) == 2**len(active)
        for path, group in paths.items():
            read = {3*i+j for i, j, z in path}
            unused = sorted(set(range(9))-read)
            assert len(group) == 2**len(unused)
            assert len({tuple(m[w] for w in unused) for m in group}) == len(group)
            checks += 1
    for bits in range(256):
        family = [S for S in range(8) if bits >> S & 1]
        union = set().union(*(rect[S] for S in family))
        assert F(len(union), 512) >= sum(probs[S] for S in family)
    return checks


def main():
    for n in (1, 2, 3):
        p = q + F(1, 2*n*4**n)
        for base, prob in [(True, p), (False, F(1, 3*n))]:
            count = sum(test(n, mode, prob, base) for mode in (0, 1, 2))
            print('n', n, 'p', prob, 'baseline', base, 'leaf moments', count, 'OK')
    print('two-copy Hall cuts at p=1/2', hall(), 'OK')
    print('k=3 feedback, 256 cuts and free masks on', feedback_menu(), 'paths OK')
    for k in range(2, 10):
        qk = F(1, 2**k)
        D = (1-qk)/(F(1, 2)-qk)
        for n in (1, 2, 3, 5, 10, 20):
            p = qk + ((1-qk)/D)**n/(2*n)
            cost = sum(comb(n, s)*D**s*max(0, p**s*(1-p)**(n-s) -
                       qk**s*(1-qk)**(n-s)) for s in range(1, n+1))/(1-qk)**n
            assert cost <= F(1, 2)
    bad = [(u, r) for u, r in one if r[0] == 1 and r[1] == u[1]]
    assert len(bad) == 4 and all(u[1]*r[1] == 1 for u, r in bad)
    print('48 exact cost tests and frozen-mask negative control OK')


if __name__ == '__main__':
    main()
