"""Exact finite identities for Sections 2-4. This finite model permits multiplicity."""
from itertools import product
from fractions import Fraction as F
from collections import defaultdict
from math import factorial

V = 4
# Integer zero-mean interaction, with beta=log(2).
g = (5, -1, -3, -1)
assert sum(g) == 0
def H(x):
    return sum(g[(a-b) % V] for j,a in enumerate(x) for b in x[:j])
def voltage(x,y):
    return sum(g[(y-a) % V] for a in x)
def power(p):
    return F(2)**p
def mass(x):
    return power(-H(x))
def charge(n):
    return (n-3)**2
def state(x):
    return tuple(sorted(x))

Z, count = [], 0
for n in range(7):
    zs = sum(mass(x) for x in product(range(V),repeat=n))
    Z.append(zs / (V**n))
    if not n:
        continue
    assert Z[-1] >= Z[-2]
    ins = defaultdict(F)
    red = defaultdict(F)
    bias = defaultdict(F)
    for x in product(range(V),repeat=n):
        for i,y in enumerate(x):
            t = x[:i] + x[i+1:]
            key = (state(t), y)
            red[key] += mass(x)/zs
            bias[key] += mass(x)*power(voltage(t,y))/zs
    for t in product(range(V),repeat=n-1):
        for y in range(V):
            ins[state(t),y] += (F(n,V) * Z[-2]/Z[-1] *
                mass(t)/(V**(n-1)*Z[-2]) * power(-voltage(t,y)))
    assert ins == red
    assert sum(bias.values())/n == Z[-2]/Z[-1]
    count += len(ins)
print("Canonical reduced configuration and site identities", count)

left, right, wrong = [defaultdict(F) for _ in range(3)]
for n in range(7):
    for x in product(range(V),repeat=n):
        w = mass(x) * power(-charge(n))/factorial(n)
        for i,y in enumerate(x):
            t = x[:i]+x[i+1:]
            left[state(t),y] += w
        if n < 6:
            for y in range(V):
                rate = w*power(-voltage(x,y))
                right[state(x),y] += rate*power(charge(n)-charge(n+1))
                wrong[state(x),y] += rate
assert left == right
bad = sum(left[k] != wrong[k] for k in left)
assert bad > 0
print("Soft-sector identities", len(left), "failures dropping the charging increment", bad)

# Two invariant components with the same density but different insertion weights.
m = (F(5,3), F(4,7))
nu = (F(2,5), F(3,5))
rho = F(7,9)
b = rho / sum(x*y for x,y in zip(nu,m))
nuplus = tuple(b*x*y/rho for x,y in zip(nu,m))
assert sum(nuplus) == 1 and nuplus != nu
for i in (0,1):
    assert b*nu[i]/nuplus[i] == rho/m[i]
    assert b*nu[i]*m[i] != rho*nu[i]
print("Distinct mixing weights, normalized component identity", len(m))
