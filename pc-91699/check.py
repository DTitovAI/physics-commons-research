"""Local exact tests for PC-91699, Python >= 3.9."""
from fractions import Fraction as F
from math import comb

def small(n):
    return F(1, 10**n)

B, M = 10000, 10**6
u, r = small(600), small(100)
eps0, eps, b = small(101), small(64), small(63)
lam = small(1300)
# e < 3 and log(10) < 3 in the Poisson Chernoff estimate.
assert M-2*B >= 2*600*3
flag = 4*u*eps0**-4
ratio = 2*u*eps0**-2
assert flag == 4*small(196) and ratio == 2*small(398)
assert flag/(1-ratio) < small(194) and eps0+small(194) < r
# B log(e) > 3000 log(10).
assert B > 3*3000
cut = 50*lam*B*M*eps**-16
ratio2 = 8*small(3000)*eps**-16
assert cut == 5*small(265) and ratio2 == 8*small(1976)
assert cut/(1-ratio2) < small(262) and eps+small(262) < b
assert r+u-r*u < small(96) and (1-b)**8 > 1-small(60)
print("Poisson tail, both infinite series majorants and stretched-grid thresholds OK")

# Condition on the number of summands and check the convolution by compositions.
for x, y in [(F(3,7), F(2,13)), (r, u)]:
    for w in range(1, 13):
        total = sum((1-x)*x**(g-1)*comb(w-1,g-1)*(1-y)**g*y**(w-g)
                    for g in range(1,w+1))
        assert total == (1-x)*(1-y)*(x+y-x*y)**(w-1)
print("Geometric sum, 24 exact coefficient tests OK")

def inside(v, k):
    return -k <= v[0] <= k+1 and -k <= v[1] <= k+1

edges = strips = 0
for k in range(1, 26):
    # Unit bonds crossing the square at the origin and translations at a fixed bond.
    cuts = [0, 0]
    for i in range(-k-1, k+2):
        for j in range(-k-1, k+2):
            for h, v in enumerate(((i+1,j), (i,j+1))):
                cuts[h] += (inside((i,j),k) != inside(v,k))
                edges += 1
    assert sum(cuts) == 8*k+8 <= 16*k
    assert 2*max(cuts) <= 2*(2*k+3)**2 <= 50*k*k
    # A retained transverse segment with endpoints outside the retired interval
    # that touches the projected interval must contain the whole bond [0,1].
    for a in range(-k-8, k+10):
        for z in range(a+1, k+10):
            if -k <= a <= k+1 or -k <= z <= k+1:
                continue
            if z >= -k and a <= k+1:
                assert a <= 0 and z >= 1
                strips += 1
    assert 2*k+2 <= 8*k+8
print("Inspected unit bonds", edges, "and transverse crossings", strips)
print("These finite tests supplement the probability argument.")
