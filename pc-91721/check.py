"""PC-91721. Exact check using the original settings and only X^2=Y^2=I.
Run with Python 3. No packages required.
"""
from collections import Counter
from itertools import product

# The first seven slots are numbered 0,...,6 and the last is 7.
seeds = ("BAAA---", "AB-B-B-", "BBA-BAA")
short = [s[-k:]+s[:-k] for s in seeds for k in range(7)]
assert len(set(short)) == 21
cube = {''.join(x): 0 for x in product('AB', repeat=7)}
for w in short + ['A'*7, 'B'*7]:
    for z in cube:
        if all(u == '-' or u == v for u,v in zip(w,z)):
            cube[z] += 1
assert set(cube.values()) == {1}
print("Seven-site patterns covered once:", len(cube))

# Expand 128*T. X,Y in slot 7 denote U,V, respectively.
expand = {'A': ('X','Y'), 'B': ('X','Y'), '-': ('-',),
          'X': ('X',), 'Y': ('Y',)}
terms = Counter()
for w in [w+'-' for w in short] + ['A'*7+'X', 'B'*7+'Y']:
    denom = 2**(w.count('A') + w.count('B'))
    for t in product(*(expand[c] for c in w)):
        count = sum(u == 'B' and v == 'Y' for u,v in zip(w,t))
        terms[t] += (-1)**count * (128//denom)
assert len(terms) == 928 and all(terms.values())
print("Nonzero original-setting terms of 128*T:", len(terms))

# All 2^16 classical assignments by integer Walsh transform.
a = [0]*65536
for word,c in terms.items():
    mask = sum(1 << (2*i + int(x == 'Y')) for i,x in enumerate(word) if x != '-')
    a[mask] += c
for bit in range(16):
    b = 1 << bit
    for i in range(len(a)):
        if not (i & b):
            u,v = a[i],a[i+b]
            a[i],a[i+b] = u+v,u-v
assert Counter(a) == {-128:32768,128:32768}
print("Deterministic F counts at 0 and 1:", a.count(128), a.count(-128))

# Keep XY and YX distinct. Do not use an anticommutation rule here.
reduce_pair = {(x,y): ('' if x == y else (x+y).replace('-',''))
               for x in '-XY' for y in '-XY'}
square = Counter()
for s,c in terms.items():
    for t,d in terms.items():
        square[tuple(reduce_pair[x,y] for x,y in zip(s,t))] += c*d
square = {w:c for w,c in square.items() if c}
target = {('',)*8:128**2}
for w in product(('XY','YX'),repeat=8):
    target[w] = -(-1)**w.count('YX')
assert square == target
print("Ordered products:", len(terms)**2)
print("Survivors in (128*T)^2: identity and", len(square)-1, "ordered commutator words")

# Substitute scalar values at a site and compare every remaining word.
freezes = 0
for site,x,y in product(range(8),(-1,1),(-1,1)):
    ans = Counter()
    for w,c in square.items():
        ans[w[:site]+w[site+1:]] += c*(x*y if w[site] else 1)
    assert {s:v for s,v in ans.items() if v} == {('',)*7:128**2}
    freezes += 1
print("One-party substitutions with T^2 = I:", freezes)
# For Pauli X,Y the product of the eight commutators is 256*Z^tensor8.
assert (128**2 + 256)*64 == 65*128**2
print("Squared eigenvalue on odd parity: 65/64")
# Direct action on an odd basis vector. Pairs of integers encode real/imaginary
# parts. Slot 7 is the high bit. The action does not refer to the square above.
pauli = []
for s,c in terms.items():
    flip = sum(1<<i for i,t in enumerate(s) if t != '-')
    ys = sum(1<<i for i,t in enumerate(s) if t == 'Y')
    u,v = ((1,0),(0,1),(-1,0),(0,-1))[s.count('Y')%4]
    pauli.append((flip,ys,c*u,c*v))

def apply(vec):
    out = {}
    for j,(r,s) in vec.items():
        for mask,ys,u,v in pauli:
            sign = (-1)**bin(j & ys).count('1')
            x,y = out.get(j^mask,(0,0))
            out[j^mask] = (x+sign*(r*u-s*v),y+sign*(r*v+s*u))
    return {j:w for j,w in out.items() if w != (0,0)}

v = apply({128:(1,0)})
assert 128 not in v and all(bin(j).count("1")%2 for j in v)
assert sum(x*x+y*y for x,y in v.values()) == 16640
assert apply(v) == {128:(16640,0)}
print("Integer Pauli action on |00000001>: <128*T> = 0, (128*T)^2 returns 16640 times input")
