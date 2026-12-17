"""Exact enclosures for the leading costs. Python 3.9+, no external modules."""
from itertools import combinations
from math import isqrt, comb
from fractions import Fraction as F

# Jiang and Liu (Hexagon 2612.01926v1), eq. (1.4), coordinates in tenths.
points = [(-10,0),(10,0),(-23,6),(23,6),(0,8),(0,-14),(-23,15),(23,15),(0,-25)]
scale = 10**14
edges = {}
for a,b in combinations(range(9),2):
    x,y = points[a]
    X,Y = points[b]
    d = (x-X)**2 + (y-Y)**2
    lo = isqrt((100*scale**2)//d)
    assert lo**2*d <= 100*scale**2 < (lo+1)**2*d
    edges[a,b] = lo

def minimum(k):
    rows = [(sum(edges[i,j] for i,j in combinations(s,2)), s)
            for s in combinations(range(9),k)]
    assert len(rows)==comb(9,k)
    lower = min(rows)[0]
    upper = lower + comb(k,2)
    sites = [s for v,s in rows if v<=upper]
    print(k, len(rows), 'in units of 1e-14:', lower, upper, 'possible minimizers (zero-based)', sites)
    return F(lower,scale), F(upper,scale)

a,b,c = map(minimum,(5,6,7))
lower,upper = 2*b[0]-a[1]-c[1], 2*b[1]-a[0]-c[0]
assert lower > F(1,100)
print('bounds for 2 C6 - C5 - C7',lower,upper)
print('Asymptotic sign only. No finite separation threshold is inferred here.')
