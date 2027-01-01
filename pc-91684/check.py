"""Exact tests for the seven-channel example. Python 3.9+, standard library."""
from collections import Counter
from itertools import combinations, product
from functools import reduce, lru_cache
from operator import xor
from math import comb

assert __debug__
idx = range(5)
pairs = list(combinations(idx, 2))
def mask(i):
    return (1 << i) | (1 << ((i+1) % 5))

def translate(S, a):
    return tuple(sorted(x ^ a for x in S))

def signature(S):
    return (len(S) % 2, reduce(xor, S, 0), tuple(
        sum((x >> i) & (x >> j) & 1 for x in S) % 2 for i, j in pairs))

def plane(i):
    return tuple(x for x in range(32) if (x & mask(i)) == x)
cosets = [sorted({translate(plane(i), a) for a in range(32)}) for i in idx]
assert all(len(c) == 8 for c in cosets)
for i in idx:
    assert len({signature(S) for S in cosets[i]}) == 1
    assert sum(signature(plane(i))[2]) == 1
assert len({signature(plane(i)) for i in idx}) == 5
for d in (1, 2):
    S = set(plane(0)) ^ set(plane(d))
    n = len(S)
    assert n == 2*d+2 and signature(S)[:2] == (0, 0)
    # Even support of size n with zero sum spans at most n-2 directions.
    # Search the full image subspace of the target alternating tensor.
    A = tuple(x for x in range(1 << (d+2))
              if (x & 1) == ((x >> 2) & 1) or d == 2)
    S = translate(S, min(S))  # move the affine support into its direction space
    sols = {T for T in combinations(A, n) if signature(T) == signature(S)}
    assert sols == {translate(S, a) for a in A}
    print("distance", d, "minimum support", n, "sets in image", len(sols),
          "translation orbits 1")

# Coefficients in increasing powers of z. The angular coefficients use
# pairs (a,b) for a+b sqrt(5). No floating point arithmetic.
def plus(*args):
    return tuple(map(sum, zip(*(p+(0,)*(max(map(len,args))-len(p)) for p in args))))
def scale(p, c):
    return tuple(c*x for x in p)
def mul(p, q):
    a = [0]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            a[i+j] += x*y
    return tuple(a)
def mon(i, j):
    assert min(i, j) >= 0
    return (0,)*i + tuple((-1)**v*comb(j, v) for v in range(j+1))
def flip(p):
    return plus(*(scale(mon(0, i), v) for i,v in enumerate(p)))
def trim(p):
    while p and p[-1] == 0:
        p = p[:-1]
    return p

# tau = sqrt(2)*(T_1-T_2). Clear z^4 (1-z)^4 on a four-hit site.
four = plus(mon(4,4), mon(0,4), mon(4,0),
            scale(mul((1,-1,1),mon(2,2)),8))
@lru_cache(None)
def sitefactor(a,b,c):
    out = mon(16-4*a-4*c, 16-4*b-4*c)
    for _ in range(c):
        out = mul(out, four)
    return out
def sites(key):
    counts = Counter()
    for row in product(*(cosets[i] for i in key)):
        occ = {}
        for i,S in enumerate(row):
            for v in S:
                occ[v] = occ.get(v,0) | (1 << i)
        if any(x not in (3,5,6,9,10,12,15) for x in occ.values()):
            continue
        w = Counter(occ.values())
        counts[w[12],w[6],w[15]] += 1
    return plus(*(scale(sitefactor(*abc),c) for abc,c in counts.items()))

# Currents have two-point coefficient 1. Multiply by 8 to clear cosine squares.
def score(key):
    a,b,c,d = key
    def dotpair(i,j,k,l):
        if i == j:
            assert k == l
            return (8,0)
        assert abs(i-j) == abs(k-l)
        return (3, -1 if abs(i-j) == 1 else 1)
    L,M,R = dotpair(a,b,c,d),dotpair(a,c,b,d),dotpair(a,d,b,c)
    site = sites(key)
    return tuple(mul(site, plus(scale(mon(0,2),p), scale(mon(2,2),q),
                   scale(mon(2,0),r), scale(mon(1,2),r-q),
                   scale(mon(2,1),p-q))) for p,q,r in zip(L,M,R))
def combine(*terms):
    a,b = [],[]
    for (x,y),(p,q) in terms:
        a.extend((scale(p,x),scale(q,5*y)))
        b.extend((scale(q,x),scale(p,y)))
    return (plus(*a),plus(*b))
def order(pair):
    return min(i for i,(a,b) in enumerate(zip(*pair)) if a or b)
D = score((0,0,0,0))
T = {}
for d in (1,2):
    A = score((0,0,d,d))
    B = score((0,d,0,d))
    C = score((0,d,d,0))
    T[d] = A
    for f,g in ((A,C),(B,B),(D,D)):
        assert all(trim(flip(p)) == trim(q) for p,q in zip(f,g))
    T[d,1] = combine(((1,0),B),((1,0),C))
    T[d,-1] = combine(((1,0),B),((-1,0),C))
orders = [order(combine(((1,0), D), ((2,0),T[1]), ((2,0),T[2])))]
for s in (-1,1):  # frequencies 2,1, with an overall factor 2
    orders.append(order(combine(((2,0),D),((-1,s),T[1]),((-1,-s),T[2]))))
orders += [order(T[d,s]) for d in (1,2) for s in (1,-1)]
assert orders == [0,2,4,8,9,12,13]
print("7 polynomial orders after clearing poles", orders)
print("indicial roots", [i-12 for i in orders])
print("exact crossing z -> 1-z of all seven label patterns verified")
# Projector overlap sum for the frequency-one and adjacent symmetric channel
# in units of 1/20. Each diagonal projector entry is 2*cos/5.
n = sum(1 for a,b in product(idx,repeat=2) if (a-b)%5 in (1,4))
assert n == 10
# 10 * (2/5) * ((sqrt(5)-1)/4) * (1/2), squared and divided by 2*5
assert n*n*6*20 == 3*(20**2)*10 and n*n*2*20 == (20**2)*10
print("squared overlap (3-sqrt(5))/20")
# Independent exact seven-by-seven recoupling. Use 10 P_p so the two
# coefficients of every tensor entry are integers. A dot below includes
# the factor of 100. Diagonal basis order: constant, frequency 2, frequency 1.
def times(x,y):
    a,b = x
    c,d = y
    return a*c+5*b*d, a*d+b*c
def total(seq):
    a,b = 0,0
    for x,y in seq:
        a += x
        b += y
    return a,b
def entry(p,a,b,c,d):
    if p < 3:
        if a != b or c != d:
            return (0,0)
        if not p:
            return (2,0)
        r = ((3-p)*(a-c)) % 5
        return (4,0) if not r else (-1,1 if r in (1,4) else -1)
    r = (p-3)//2+1
    if (a-b)%5 not in (r,5-r):
        return (0,0)
    if (a,b)==(c,d):
        return (5,0)
    if (b,a)==(c,d):
        return (5 if p%2 else -5,0)
    return (0,0)
rows = range(7)
dim = [1,2,2,5,5,5,5]
tensor = list(product(idx,repeat=4))
def gram(p,q,swap):
    return total(times(entry(p,a,b,c,d),entry(q,a,d,c,b) if swap else entry(q,a,b,c,d))
                 for a,b,c,d in tensor)
G = [[gram(p,q,True) for q in rows] for p in rows]
for p,q in product(rows,repeat=2):
    assert gram(p,q,False) == (100*dim[p]*(p==q),0)
    assert G[p][q] == G[q][p]
    assert total(scale(times(G[p][r],G[r][q]),10//dim[r])
                 for r in rows) == (100000*dim[p]*(p==q),0)
assert times(G[2][3],G[2][3]) == scale((3,-1),10000*dim[2]*dim[3]//20)
print("all 49 Gram and orthogonality identities verified exactly over Q(sqrt(5))")
print("additional Wronskian zero multiplicity", -3*sum(i-12 for i in orders)+21)
