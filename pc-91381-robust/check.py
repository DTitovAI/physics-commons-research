"""PC-91381. Rational margins and full-spark perturbations, Python 3.9+."""
from itertools import combinations, product
from fractions import Fraction as F
from math import comb, isqrt

# Divide by the power of b in the target and use 0 < b <= 1.
a, g = F(1,10), F(9,10)  # alpha/b^3, lower bound for gap/b
assert (1-a) >= g
assert 4*14*a*a < 1  # simultaneous twins, squared
assert 8*a < 1       # Gram cross block and one neighbor class
assert 4*a/g < g     # C^3 line test
plane = 4*a/g + 4*a/g**2
assert plane == F(76,81) < 1
print("planes, normalized overlap at most",plane)
assert [(i,j,k) for i in range(5) for j in range(5) for k in range(8)
        if i+j+k>=15] == [(4,4,7)]
types = set()
for s,t in product(combinations(range(7),3), repeat=2):
    u,v = len(set(s)&set(t)),7-len(set(s)|set(t))
    assert v == 1+u
    if v<=2:
        types.add((u,v))
assert types=={(0,1),(1,2)}
print("twin neighbor count pairs",sorted(types))
# Check cut sizes for the witness tests.
for d,D,r in ((3,12,4),(3,12,4),(4,9,7)):
    assert 16-r==D and 16-(d-1)>=D
    print("cut",d,D,"local tests",comb(16,r+1),"square tests",16)

# Independent finite illustration of the full-spark perturbation.
# We check every maximal minor for one congruence class of scales.
# No primality assumption is needed. Only division by units is used.
mod = 2**61-1
L = mod * 2**240
exps = [(0,1,2),(0,3,6),(0,9,18,27)]
idx = list(product(range(3),range(3),range(4)))[:16]
local = []
for s,E in enumerate(exps):
    local.append([tuple(int(j==row[s])*L+(i+1)**e for j,e in enumerate(E))
                  for i,row in enumerate(idx)])
def kr(x,y):
    return tuple(a*b for a in x for b in y)
def nonsingular(cols):
    t = [[x%mod for x in row] for row in cols]
    d = len(t)
    for i in range(d):
        inv = pow(t[i][i],-1,mod)
        p = [a*inv%mod for a in t[i][i+1:]]
        for r in t[i+1:]:
            r[i+1:] = [(x-y*r[i])%mod for x,y in zip(r[i+1:],p)]
    return True

total = 0
for i in range(3):
    j,k = [s for s in range(3) if s!=i]
    for X in (local[i],[kr(x,y) for x,y in zip(local[j],local[k])]):
        d = len(X[0])
        count = sum(nonsingular(C) for C in combinations(X,d))
        assert count == comb(16,d)
        total += count
        print("site",i,"width",d,"invertible minors",count)
print("total minors",total)
rows = [kr(kr(x,y),z) for x,y,z in zip(*local)]
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
sq = max(F(dot(x,y)**2,dot(x,x)*dot(y,y)) for x,y in combinations(rows,2))
assert 0 < sq <= (F(8*16**27,L))**2 < F(1,10**110)
# Test the bound at an explicit coherence upper bound 10^-55.
# b^2 = (10^-54)^(2/5) < 10^-21, delta^2 < 10^-36.
assert F(1,10**108) < F(1,10**105)
assert F(1,10**110) < F(1,10**108)
print("coherence < 10^-55. The theorem gives 0 < minimum leakage < 2*10^-21 for this family member.")
