"""Finite cross-checks. No external packages. Run with assertions enabled."""
from collections import Counter
from itertools import combinations
from math import comb
import sys

assert __debug__
assert sys.version_info >= (3, 9)


def graphs(n, r):
    """Every labeled symmetric loopless matrix, row sums r, off-diagonal < r."""
    a = [[0] * n for _ in range(n)]
    d = [r] * n

    def visit(i, j):
        if i == n - 1:
            if d[i] == 0:
                yield tuple(tuple(row) for row in a)
            return
        if d[i] == 0:
            yield from visit(i+1, i+2)
            return
        if j == n or sum(d[j:]) < d[i]:
            return
        for k in range(min(r-1, d[i], d[j])+1):
            a[i][j] = a[j][i] = k
            d[i] -= k
            d[j] -= k
            yield from visit(i, j+1)
            d[i] += k
            d[j] += k
        a[i][j] = a[j][i] = 0
    yield from visit(0, 1)


def edges(a):
    return [(i,j) for i,j in combinations(range(len(a)),2) for _ in range(a[i][j])]


def canonical(a, r):
    remaining = set(range(len(a)))
    while remaining:
        part = {next(iter(remaining))}
        while True:
            new = part | {j for i in part for j,t in enumerate(a[i]) if t}
            if new == part:
                break
            part = new
        remaining -= part
        if len(part) != 4 or any(sorted(t for t in a[i] if t) != [1,r-1] for i in part):
            return False
    return True


def cover_poly(a):
    """Coefficients in x using inclusion-exclusion on uncovered vertices."""
    n = len(a)
    c = [0] * (sum(map(sum,a))//2 + 1)
    for k in range(n+1):
        for subset in combinations(range(n), k):
            e = sum(a[i][j] for i,j in combinations(subset,2))
            c[e] += (-1)**(n-k)
    return c


def brute(a):
    """Enumerate every subset of individual sites and tabulate cover sizes."""
    es = edges(a)
    hit = [(1<<i) + (1<<j) for i,j in es]
    full = (1<<len(a)) - 1
    c = [0]*(len(es)+1)
    for k in range(len(es)+1):
        for group in combinations(hit,k):
            v = 0
            for b in group:
                v |= b
            c[k] += (v == full)
    return c


def crosscheck(a, c):
    assert brute(a) == [sum(c[j]*comb(j,k) for j in range(k,len(c))) for k in range(len(c))]


def compare(a,r,exhaustive=False):
    n = len(a)
    assert all(sum(row)==r and max(row)<r for row in a)
    assert all(a[i][i]==0 for i in range(n))
    c = cover_poly(a)
    if exhaustive:
        crosscheck(a,c)
    eq = canonical(a,r)
    for num,den in [(1,7),(1,2),(1,1),(2,1),(7,1)]:
        # lambda = num/den. Exact scaled weights, x = (num+den)/num.
        z = sum(v*(num+den)**j*num**(len(c)-1-j) for j,v in enumerate(c))
        t = (num+den)**(2*r-2)*den**2 + ((num+den)**2-den**2)*((num+den)**(r-1)-num**(r-1))**2
        assert z>0 and z**4 <= t**n and (z**4 == t**n)==eq
    return eq


def pairs():
    count = 0
    for r in range(2,18):
        for s in range(1,r):
            for w in (1,2,7):
                x = w+1
                y,z = x**s,x**(r-s)
                t = x**(2*r)-4*x**r+2*(x+x**(r-1))-1
                q = sum(comb(r-s,i)*comb(r-s,j)*w**(i+j)*(y-1+int(i>0 and j>0))**2
                        for i in range(r-s+1) for j in range(r-s+1))
                assert q == x**(2*r)-4*x**r+2*(y+z)-1
                assert q<=t and (q==t)==(s in (1,r-1))
                assert 2*w**2 <= 2*w*(y-1) <= q
                count += 1
    print('Pair norm and minor checks:',count)


def special():
    # A cubic graph with three odd regions attached to a single vertex by bridges.
    a = [[0]*10 for _ in range(10)]
    for j in (1,4,7):
        for u,v,s in ((0,j,1),(j,j+1,1),(j,j+2,1),(j+1,j+2,2)):
            a[u][v]=a[v][u]=s
    assert not compare(a,3,True)
    # The doubled triangular region has its one vertical edge.
    b = [row[1:7] for row in a[1:7]]
    b[0][3] = b[3][0] = 1
    assert not compare(b,3,True)
    for r in (6,8,10,12):
        for n in (3,5,7):
            g = [[r//2 if (i-j)%n in (1,n-1) else 0 for j in range(n)] for i in range(n)]
            assert not compare(g,r,n*r<=24)
    print('Bridge obstruction, its region double and 12 closed odd cycles checked.')


if __name__ == '__main__':
    pairs()
    special()
    for n,r in [(3,6),(4,6),(4,8),(5,4),(5,6),(6,3),(6,4),(7,2),(8,2)]:
        cases = Counter(compare(a,r,n*r<=16) for a in graphs(n,r))
        assert sum(cases.values())
        print('Dual vertices',n,'degree',r,'labeled cases',sum(cases.values()),'equality',cases[True])
    print('Five positive rational activities tested by exact integer arithmetic.')
    print('All tests passed.')
