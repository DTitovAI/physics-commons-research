"""Finite exact checks for ZYZY on even tori. Python 3.10+."""
from collections import deque, Counter
from itertools import combinations, product
from functools import reduce
from operator import xor


def basis(rows):
    d = {}
    for r in rows:
        while r:
            k = r.bit_length()
            if k in d:
                r ^= d[k]
            else:
                d[k] = r
                break
    return d


def test(L):
    n = L * L
    mask = (1 << n) - 1
    def site(i, j):
        return 1 << ((i % L) * L + j % L)
    def sym(u, v):
        return (((u >> n) & v).bit_count() + (u & (v >> n)).bit_count()) % 2
    groups = [[], []]
    for i, j in product(range(L), repeat=2):
        y = site(i+1,j) + site(i,j+1)
        z = y + site(i,j) + site(i+1,j+1)
        groups[(i+j) % 2].append(y | (z << n))
    W = sum(groups, [])
    assert all(not sym(u,v) for u,v in combinations(W,2))
    for sign in (0, 2):
        for color in groups:
            phase = acc = 0
            for p in color:
                # Each Y contributes i in XZ order.
                phase += sign + 2 + 2 * ((acc >> n) & p).bit_count()
                acc ^= p
            assert acc == 0 and phase % 4 == 0
    piv = basis(W)
    assert len(piv) == n-2
    def scalar(r):
        while r and r.bit_length() in piv:
            r ^= piv[r.bit_length()]
        return r == 0
    def syndrome(u):
        return sum(sym(u,p) << j for j,p in enumerate(W))
    row = (1 << L) - 1
    assert not syndrome(row) and not scalar(row)
    print('L', L, 'rank',len(piv),'two signs OK, logical X row verified')
    if L != 4:
        return
    def err(k, p):
        return ((p & 1) << k) | ((p >> 1) << (n+k))
    count = 0
    for t in range(1,L):
        for support in combinations(range(n),t):
            for axes in product((1,2,3),repeat=t):
                u = reduce(xor, map(err,support,axes))
                assert syndrome(u) or scalar(u)
                count += 1
    print('Paulis of weights 1 to 3 checked',count)
    moves = [(u,syndrome(u)) for k in range(n) for u in [err(k,p) for p in (1,2,3)]]
    rep, w, queue = {0:0}, {0:0}, deque([0])
    while queue:
        s = queue.popleft()
        for u,t in moves:
            if s^t not in w:
                rep[s^t] = rep[s]^u
                w[s^t] = w[s]+1
                queue.append(s^t)
    assert len(w) == 1 << (n-2)
    edges = 0
    for s,r in rep.items():
        assert syndrome(r) == s and ((r & mask) | (r >> n)).bit_count() == w[s]
        for u,t in moves:
            assert abs(w[s]-w[s^t]) <= 1
            if max(w[s],w[s^t]) <= 1:
                assert scalar(rep[s^t]^u^r)
                edges += 1
    print('minimum-weight histogram',sorted(Counter(w.values()).items()))
    print('nonzero compressed one-site blocks with both weights <= 1', edges)
    # Negative control at half distance. Two short errors can differ logically.
    left = (1 << (L//2))-1
    right = row^left
    assert syndrome(left) == syndrome(right) and not scalar(left^right)
    assert w[syndrome(left)] == L//2
    print('half-distance ambiguity detected, max distance at two defects',
          max(w[s] for s in w if s.bit_count()==2))


if __name__ == '__main__':
    for L in range(2,13,2):
        test(L)
