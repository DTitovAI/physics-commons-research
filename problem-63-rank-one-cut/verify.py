"""Enumerate by edge subsets, independently of the Hermite formula."""
import json
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

assert __debug__
def census(n, edges):
    total = 0
    one = [0] * len(edges)
    two = {}
    for size in range(n):
        for group in combinations(range(len(edges)), size):
            labels = list(range(n))
            w = Q(1)
            for e in group:
                u, v, z = edges[e]
                a, b = labels[u], labels[v]
                if a == b:
                    break
                labels = [a if t == b else t for t in labels]
                w *= z
            else:
                total += w
                for e in group:
                    one[e] += w
                for ef in combinations(group, 2):
                    two[ef] = two.get(ef, 0) + w
    return total, one, two


def hermite(x, s):
    p = [Q(1)]
    for a in x:
        p = [b + c*a for b, c in zip(p + [0], [0] + p)]
    h = [Q(1), s]
    for k in range(1, len(p)+3):
        h.append(s * h[-1] - k*h[-2])
    return p, h


def count(x):
    p, h = hermite(x, sum(x))
    return 1 + sum(a*b for a, b in zip(p[2:], h))


def merge(x, groups):
    return [sum(x[i] for i in g) for g in groups] + [x[i] for i in range(len(x)) if all(i not in g for g in groups)]


def test(x):
    x = list(map(Q, x))
    n = len(x)
    edges = [(i,j,x[i]*x[j]) for i,j in combinations(range(n), 2)]
    total, one, two = census(n, edges)
    assert total == count(x)
    for e,(i,j,w) in enumerate(edges):
        assert one[e] == w*count(merge(x, [{i,j}]))
    hits = [0, 0]
    for e,f in combinations(range(len(edges)), 2):
        i,j,u = edges[e]
        k,l,v = edges[f]
        E,F = {i,j},{k,l}
        U = E | F
        s = sum(x)
        t = sum(x[i] for i in U)
        both = two[e,f] / (u*v)
        assert both == count(merge(x, [E,F] if len(U)==4 else [U]))
        delta = (one[e]*one[f] - two[e,f]*total) / (u*v)
        p,h = hermite([x[i] for i in range(n) if i not in U], s)
        q = sum(a*b for a,b in zip(p,h))
        a = count(merge(x,[U]))
        b = sum(a0*b0 for a0,b0 in zip(p,h[1:]))/q
        assert b>=t and q>0 and 0<a/q<t/b+1/(b*b)
        if len(U) == 4:
            assert delta > u*v*q*both
            hits[0] += 1
        else:
            r = x[next(iter(E-F))] * x[next(iter(F-E))]
            assert delta > r*r*q*q
            hits[1] += 1
    return hits


allhits = [0, 0]
for n in range(3,8):
    for x in ([1]*n, [Q(i+2, i+1) for i in range(n)],
              [Q(10)**(i-n//2) for i in range(n)]):
        allhits = [a+b for a,b in zip(allhits,test(x))]
print("All forest counts, contractions and strict gaps verified.", *allhits, "(disjoint, adjacent)")
w = json.loads(Path('submission/graph.json').read_text())
edges = [(i,j,Q(a,b)) for i,j,a,b in w['edges']]
e,f = w['designated']
z,one,two = census(w['n'],edges)
data = json.loads(Path('check_output.txt').read_text())
scale = int(data['scaled_sums']['Q'])
assert all(v*scale == int(data['scaled_sums'][k]) for k,v in
           dict(Z=z,Z_e=one[e],Z_f=one[f],Z_ef=two[e,f]).items())
gap = (two[e,f]*z-one[e]*one[f])*scale**2
assert gap == int(data['scaled_gap']) < 0
print("Control scaled gap", gap)
