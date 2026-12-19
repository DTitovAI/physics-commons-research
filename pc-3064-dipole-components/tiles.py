"""Finite lemma for PC-3064. Python 3.9+, standard library.

Bits are ordered x + 4*y. For each triple, use its largest internal
component with ties resolved by the smallest member.
"""
from functools import lru_cache
from itertools import product

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def bit(x, y):
    return 1 << (x + 4*y)


@lru_cache(None)
def label(a):
    n = sx = sy = 0
    while a:
        j = (a & -a).bit_length()-1
        n += 1
        sx += (j % 4)-1
        sy += (j // 4)-1
        a &= a-1
    return n-8, sx-4, sy-4


def components():
    states = range(1 << 16)
    parent = list(states)

    def root(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for x, y in product(range(2), repeat=2):
        mask = sum(bit(i, j) for i in range(x, x+3) for j in range(y, y+3))
        first = {}
        for a in states:
            key = (a & ~mask, label(a & mask))
            b = first.setdefault(key, a)
            parent[root(a)] = root(b)
    groups = {}
    for a in states:
        groups.setdefault(root(a), []).append(a)
    chosen = {}
    for group in groups.values():
        key = label(group[0])
        assert all(label(a) == key for a in group)
        if key not in chosen or len(group) > len(chosen[key]):
            chosen[key] = frozenset(group)
    assert sum(map(len,groups.values())) == len(states)
    return chosen


zone = set(product(range(-1, 2), range(-2, 3), range(-2, 3)))
C = components()
assert zone <= C.keys()


def after(key, add, remove):
    assert not (add & remove)
    return tuple(a+b-c for a, b, c in zip(key, label(add), label(remove)))


@lru_cache(None)
def possible(key, add, remove):
    target = after(key, add, remove)
    # An interface edit is only one tile's part of a joint move.
    return any(a & (add | remove) == remove and (a ^ add ^ remove) in C.get(target, ())
               for a in C.get(key, ()))


def path(key, edits):
    for add, remove in edits:
        assert possible(key, add, remove), (key, add, remove)
        key = after(key, add, remove)
    return key


def test(transpose):
    def f(x,y):
        return bit(y,x) if transpose else bit(x,y)

    def K(q,u,v):
        return (q,v,u) if transpose else (q,u,v)

    # Adjacent tiles A (left) and B (right). Join their boundary columns.
    A = (0, f(3,1))
    B = (f(0,1) | f(0,2), f(1,2))
    A2 = (f(3,1) | f(3,2), f(2,2))
    B2 = (0, f(0,1))
    counts = [0]*4
    for q,u,v in sorted(zone):
        if v < 2:
            for x in (0,3):
                assert path(K(q,u,v), [(f(x,2),f(x,1))]) == K(q,u,v+1)
                counts[0] += 1
        if u < 2:
            assert path(K(q,u,v), [A,A2]) == K(q,u+1,v)
            counts[1] += 1
        if u > -2:
            assert path(K(q,u,v), [B,B2]) == K(q,u-1,v)
            counts[1] += 1
    for q in (0,1):
        assert path(K(q,1,0), [A]) == K(q-1,-1,0)
        assert path(K(-q,1,0), [B]) == K(1-q,-1,0)
        counts[2] += 2

    # Any part of the three inner sites of the exterior unit edit.
    least = len(zone)
    for x in (0,3):
        inside = 1 if x == 0 else 2
        for t,s in product(range(4), repeat=2):
            if abs(s-t) != 1:
                continue
            for subset in range(1,8):
                rm = (f(x,t) if subset & 1 else 0) | (f(x,s) if subset & 2 else 0)
                inc = f(inside,s) if subset & 4 else 0
                for add,remove in [(inc,rm),(rm,inc)]:
                    choices = sum(after(k,add,remove) in zone and possible(k,add,remove)
                                  for k in zone)
                    assert choices > 0
                    least = min(least,choices)
                    counts[3] += 1
    print('Transposed',transpose,'tangent, normal, charge, exterior tests',counts,
          'minimum exterior choices',least)


if __name__ == '__main__':
    print('Binary tile states',1 << 16,'labels used',len(zone),
          'smallest selected size in box',min(len(C[k]) for k in zone))
    test(False)
    test(True)
