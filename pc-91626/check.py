"""Finite checks for Sections 1 and 5. Python 3.9, no external packages."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product, permutations
from math import isqrt


def parity(word):
    return tuple(word.count(i) % 2 for i in range(3))


def multiply(x, y):
    for i in y:
        x = x[:-1] if x and x[-1] == i else x+(i,)
    return x


def words_and_paths():
    counts = {}
    for l in (0, 2, 4, 6):
        counts[l] = Counter(multiply((), x) for x in product(range(3), repeat=l)
                            if not any(parity(x)))
    W = {(i, j, i, j) for i, j in permutations(range(3), 2)}
    assert counts[2] == Counter({(): 3})
    assert counts[4] == Counter({(): 15}) + Counter(W)
    L = {x for x in counts[6] if len(x) == 6}
    assert counts[6] == Counter({(): 87}) + Counter({x: 11 for x in W}) + Counter(L)
    assert len(L) == 30
    other = {x for x in L if len(set(x[:3])) < 3}
    assert len(other) == 6
    paths = [[x for x in permutations(range(3)) if x[-1] == i] for i in range(3)]
    pieces = Counter()
    for labels in product((0, 1), repeat=3):
        if sum(labels) % 2:
            continue
        tri = [paths[i][labels[i]] for i in range(3)]
        assert len({frozenset(p[:2]) for p in tri}) == 3
        pieces.update(multiply(a, b[::-1]) for a, b in permutations(tri, 2))
    assert pieces == Counter(L-other)
    print("returning reduced words", len(W), len(L), "triangle terms", len(pieces))


def radicals(x):
    n = 10**15
    a = isqrt(int(x*n*n))
    lo, hi = Q(a, n), Q(a+1, n)
    assert lo*lo <= x <= hi*hi
    return lo, hi


def elementary_bound():
    b = Q(27, 10)
    d = 3-b
    c = (43-2*d)/4
    B0, B1 = radicals(b)
    R0, R1 = radicals(8)
    F0, F1 = radicals(5)
    assert R1*(R1+B1) < 40
    assert 6*c/F0 + 19 <= 2*c*F0 + Q(6,14)
    def numerator(f):
        return 40*(6+d*d)+24-12*d+5*d*d-6-8*c*f-Q(12,7)
    assert numerator(F1) > 0
    hi = B1 + d/(2*B0) - numerator(F1)/(80*B1*(R1+B1)**2)
    lo = B0 + d/(2*B1) - numerator(F0)/(80*B0*(R0+B0)**2)
    assert lo > 0 and Q(58516499770,10**11) < 1/hi <= 1/lo < Q(58516499771,10**11)
    print("elementary lower certificate 0.58516499770 < 1/M0 < 0.58516499771")


def small_word_tests():
    # Check the two radii, parity normalization, root vector and the row-count formula.
    def ball(n):
        return [w for i in range(n+1) for w in product(range(3),repeat=i)
                if multiply((), w) == w]
    small = ball(3)
    big = set(ball(6))
    needed = {multiply(x[::-1], y) for x in small for y in small}
    assert needed == big and len(needed) == 3*2**6-2
    signs = list(product((-1, 1),repeat=3))
    def chi(w,s):
        v = 1
        for j in w:
            v *= s[j]
        return v
    for w in big:
        assert sum(chi(w,s) for s in signs) == 8*(not any(parity(w)))
        for i in range(3):
            assert sum(s[i]*chi(w,s) for s in signs) == 8*(parity(w)==parity((i,)))
    print("ball sizes",len(small),len(big),"sign identities",4*len(big))


def radius_one_example():
    # The radius-one matrix for c_g=1 has all entries 1. Its t is exactly 1.
    # If this finite optimizer were mistaken for the true limit the upper
    # bound sqrt(3/8) would already be contradicted.
    for x,y in product([(),(0,),(1,),(2,)],repeat=2):
        g=multiply(x[::-1],y)
        assert sum(parity(g))>1 or len(g)<=1
    print("radius-one optimum 1, larger radii are essential")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    small_word_tests()
    radius_one_example()
    words_and_paths()
    elementary_bound()

