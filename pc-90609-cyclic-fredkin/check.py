"""Run with Python 3. Check every word, including vertices with mismatch marks."""
from itertools import product
from math import gcd

# 0,...,s-1 are ups, s,...,2s-1 are downs.
def label(w, s, reverse=False):
    n = len(w)
    a = list(range(n))
    while len(a) > 1:
        order = range(len(a)-1, -1, -1) if reverse else range(len(a))
        j = next((j for j in order if w[a[j-1]] + s == w[a[j]]), None)
        if j is None:
            break
        if len(a) == 2:
            return ('empty', a[j-1] % 2), True
        del a[j]
        del a[j-1]
    safe = len({w[i] // s for i in a}) == 1
    if len(a) == n:
        return ('frozen', w), safe
    core = tuple((w[i], i % 2 if n % 2 == 0 else -1) for i in a)
    return ('mobile', min(core[j:] + core[:j] for j in range(len(core)))), safe

def necklaces(q, m):
    return sum(q ** gcd(i, m) for i in range(m)) // m

def formula(n, s):
    frozen = 2 * s**n
    if n % 2:
        return frozen + 2 * sum(necklaces(s, m) for m in range(1, n, 2))
    return frozen + 2 + 2 * sum(necklaces(s*s, j) for j in range(1, n//2))

def all_components(n, s):
    B = [[int(j != i+s) for j in range(2*s)] for i in range(2*s)]
    matrix = B
    trace = {}
    for k in range(1,n+1):
        trace[k] = sum(row[i] for i,row in enumerate(matrix))
        matrix = [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in matrix]
    count = trace[n] + 2*int(n%2 == 0)
    for m in range(n-2,0,-2):
        shifts = range(0,m,gcd(n,2))
        top = sum(trace[gcd(m,t)] for t in shifts)
        assert top % len(shifts) == 0
        count += top//len(shifts)
    return count

def test(n, s):
    # Build the undirected graph directly. A forward hop is enough since
    # every edge is joined as an undirected edge and all sources are visited.
    words = list(product(range(2*s), repeat=n))
    index = {w:i for i,w in enumerate(words)}
    parent = list(range(len(words)))
    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    def edge(i, v):
        a, b = root(i), root(index[tuple(v)])
        if a != b:
            parent[b] = a
    marked = set()
    for i,w in enumerate(words):
        for j in range(n):
            k, h = (j+1) % n, (j+2) % n
            if w[j] >= s or w[k] < s:
                continue
            if w[j] != w[k] - s:
                marked.add(i)
                continue
            v = list(w)
            v[j], v[k], v[h] = w[h], w[j], w[k]
            edge(i, v)
            v = list(w)
            for b in range(s):
                if b != w[j]:
                    v[j], v[k] = b, b+s
                    edge(i, v)
    killed = {root(i) for i in marked}
    by_component, by_label = {}, {}
    hidden = 0
    for i,w in enumerate(words):
        r = root(i)
        key, safe = label(w, s)
        assert (key, safe) == label(w, s, True)
        assert by_component.setdefault(r,key) == key
        assert by_label.setdefault(key,r) == r
        assert safe == (r not in killed)
        hidden += (not safe and i not in marked)
    assert len(by_component) == all_components(n, s)
    d = len(by_component) - len(killed)
    assert d == formula(n, s)
    if s == 1:
        assert d == n + 2 - n%2
    if n % 2 == 0:
        alt = (0,s)*(n//2)
        assert root(index[alt]) != root(index[alt[::-1]])
        if n >= 4 and s >= 2:
            a = (0,1) + (0,s)*((n-2)//2)
            assert root(index[a]) != root(index[a[1:] + a[:1]])
    if s >= 2:
        a = (1,) + (0,)*(n-1)
        assert root(index[a]) != root(index[a[1:] + a[:1]])
        if n >= 4:
            assert hidden > 0
    print(s, n, len(words), len(by_component), len(killed), hidden, d)
    return len(words)

if __name__ == '__main__':
    print('s N words components killed unmarked_in_killed D')
    total = sum(test(n, s) for s, stop in [(1,10),(2,9),(3,6),(4,5)]
                for n in range(3,stop+1))
    print('All tests passed. Words checked', total)
