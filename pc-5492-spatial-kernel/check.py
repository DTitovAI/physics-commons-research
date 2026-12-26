"""Finite diagnostics only. Run with Python 3.9+ and assertions enabled."""
from fractions import Fraction
from itertools import product
from math import pi
from cmath import exp
from random import Random
from collections import Counter
assert __debug__
rng = Random(5492)
alpha = 0.2

# A finite torus for evaluating stencils. Physical angle addition is multiplication here.
def sites(b):
    return product(range(b), repeat=2)

def circle():
    return exp(2j*pi*rng.random())

def field(b):
    return {i: (circle(), circle()) for i in sites(b)}

def near(x, i, u, v):
    b = int(len(x)**0.5)
    return x[(i[0]+u) % b, (i[1]+v) % b]

def C(x, sign=1):
    out = {}
    for i, (z, w) in x.items():
        r = sign*alpha*(w+near(x, i, 1, 0)[1]+near(x, i, 0, 1)[1]).real
        out[i] = ((z+r)/(1+r*z), w)
    return out

def S(x):
    out = {}
    for i, (z, w) in x.items():
        a, b = near(x, i, -1, 0)
        c, d = near(x, i, 0, -1)
        out[i] = (z*z*w*a*c, z*w*b*d)
    return out

def plus(x, y):
    return {i: (z*y[i][0], w*y[i][1]) for i, (z, w) in x.items()}

def B(x):
    out = {}
    for (i, j), (z, w) in x.items():
        k = i//2, j//2
        a, b = out.get(k, (1, 1))
        out[k] = a*z, b*w
    return out

def error(x, y):
    assert set(x) == set(y)
    return max(abs(a-b) for i in x for a, b in zip(x[i], y[i]))

def F(x, y):
    return C(plus(S(x), B(C(y, -1))))

def blocked(a, kicks):
    if len(a) == 1:
        assert len(kicks) == 1
        return [plus(C(S(a[0])), kicks[0])]
    h = len(kicks)//2
    middle = blocked(a[1:], kicks[:h])
    return [F(*a[:2])] + blocked(middle, kicks[h:])

def direct(a, kicks):
    rows = [a[:]]
    d = len(a)-1
    for tick in range(len(kicks)):
        x = rows[-1]
        y = x[:]
        for i in range(d):
            if tick % 2**(d-i) == 0:
                y[i] = F(x[i], x[i+1])
        y[-1] = plus(C(S(x[-1])), kicks[tick])
        rows.append(y)
    return rows[-1]

for N in range(4):
    a = [field(3*2**n) for n in range(N+1)]
    kicks = [field(3*2**N) for _ in range(2**N)]
    assert all(error(C(C(x), -1), x) < 1e-12 for x in a)
    assert max(map(error, direct(a, kicks), blocked(a, kicks))) < 1e-11
print("Finite clock recursion and inverse on periodic meshes, depths 0..3: OK")

# Exact overlap counts, and the constant Laurent coefficient after averaging one z.
a = Fraction(1, 5)
s = {(0, 0), (1, 0), (0, 1)}
for v in [(1, 0), (0, 1), (-1, 0), (0, -1), (2, 0)]:
    count = len(s & {(x+v[0], y+v[1]) for x, y in s})
    assert a*a*count/2 == (0 if v == (2, 0) else Fraction(1, 50))
for j in range(-6, 7):
    r = j/10
    assert abs(sum((z+r)/(1+r*z) for z in
                   (exp(2j*pi*k/128) for k in range(128)))/128 - r) < 1e-12
print("Neighbor covariance at alpha=1/5: 1/50. Circle quadrature sanity check: OK")

# Pulse influence at time two for zero initial state. Count multiplicities separately.
for N in range(9):
    I = list(sites(2**N))
    yy = Counter((i-k, j-l) for i, j in I for k, l in s)
    assert max(yy.values()) <= 3 and sum(yy.values()) == 3*4**N
    assert len(yy)+2*len(I) <= 5*4**N

# Determine the last label by causal recursion, with no closed formula in the loop.
last = list(range(1025))
for d in range(8):
    assert all(last[m] == 2+(m-2)*2**d for m in range(2, len(last)))
    row = [0]
    for m in range(1, len(last)//2+1):
        row.append(max(row[-1], last[2*m-2]))
    last = row
print("Time-two multiplicities at depths 0..8 and fresh tick labels at depths 0..7: OK")
