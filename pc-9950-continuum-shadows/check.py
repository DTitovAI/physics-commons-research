"""Finite algebra tests only. No fitted or simulated QCD coefficients."""
from fractions import Fraction as Q
from math import factorial as fac
from itertools import product

def prod(a, b):
    return [(x*y, r*s) for x, r in a for y, s in b]

def neg(a):
    return [(x, -r) for x, r in a]

def mu(a, k):
    return sum(r*x**k for x, r in a)

def pair(x, sign):
    return [(x, 1), (-x, sign)]

def entry(rho, u):
    return [(s/(1-s*a), r*t/(1-s*a)) for (s, r), (a, t) in product(rho, u)]

def cof(M):
    out = []
    for j in range(3):
        l, r = (j+1) % 3, (j+2) % 3
        out.append(prod(M[0][l], M[1][r])+neg(prod(M[1][l], M[0][r])))
    return out

def ker(row, z, k):
    return sum(r*fac(k)*s**k/(1-s*z)**(k+1) for s, r in row)

rho = [pair(Q(1), -1), pair(Q(2, 3), -1)]
u = [pair(Q(j, 12), 1) for j in (1, 2, 3)]
w = pair(Q(1, 8), -1)
M = [[entry(row, v) for v in u] for row in rho]
D = cof(M)
B = [prod(a, w) for a in D]
K = 4
assert max(abs(b)+abs(a) for j in range(3)
           for b, _ in B[j] for a, _ in u[j]) < 1
assert all(mu(b, 5) != 0 for b in B)
for k in range(18):
    for col in range(3):
        assert mu(B[col], k) == mu(D[col], k)*mu(w, k)
        if k % 2 == 0:
            assert mu(B[col], k) == 0
    for row in range(2):
        for j in range(3):
            assert mu(M[row][j], k)*fac(k) == sum(r*ker(rho[row], a, k)
                                                   for a, r in u[j])
        assert sum(mu(M[row][j], k)*mu(D[j], k) for j in range(3)) == 0
print("18 moment indices, two independent rows and three columns: exact")
print("Nonzero shifted columns:", sum(mu(b, 5) != 0 for b in B))

def direct(row, t, k, beta_power):
    return sum(r*h*b**beta_power*(-1)**k*ker(row, a+t*b, k)
               for j in range(3) for a, h in u[j] for b, r in B[j])

# The symmetric atoms model differentiated bumps in this finite test.
# Direct evaluation uses rational kernels, without a Taylor truncation.
for row in rho+[rho[0]+rho[1]]:
    for t in (Q(1, 3), Q(7, 6), Q(23, 5), Q(37, 7)):
        assert direct(row, t, K, K) == 0
    assert direct(row, Q(7, 6), 0, K) != 0
    assert direct(row, Q(7, 6), K, 0) != 0
print("12 exact off-pole evaluations, including a dependent row: zero")
print("Dropping either shift separately: 6/6 defects detected")

# A finite-rank exception in the low moments. A polynomial subtraction
# z^3 disappears after differentiating K=4 times.
for j in range(3):
    for b, _ in B[j]:
        for a, _ in u[j]:
            z = a + b*Q(7, 6)
            assert sum((-1)**i * Q(fac(4), fac(i)*fac(4-i))*(z+i)**3
                       for i in range(5)) == 0
print("Cubic subtraction: fourth differences vanish")

# An extra moment row with an actual logarithmic cut. Integral of
# (1-s*z)^(-1) over 0<=s<=1 is -log(1-z)/z. For the separate
# point-jet column j the j-th derivative divided by j! at alpha=0
# has k-th coefficient binom(k+j,j)/(k+j+1).
def coeff(k, j):
    return Q(fac(k+j), fac(k)*fac(j)*(k+j+1))

for k in range(1, 32, 2):
    row = [coeff(k, j) for j in (0, 2)]
    d = [row[1], -row[0]]
    assert sum(x*y for x, y in zip(row, d)) == 0
    assert sum(coeff(k+K, j)*y for j, y in zip((0, 2), d)) != 0
print("Logarithmic cut toy row: 16 exact cancellations, 16 misalignments detected")

# The moment coefficient of the twice differentiated kernel has the
# correct factorial and index shift. Test the two extra slice factors.
for k in range(10):
    for q in (Q(1, 5), Q(2, 3)):
        for row in rho:
            expected = ker(row, q, k+2)
            got = sum(r*s**2*(k+2)*(k+1)*fac(k)*s**k/(1-s*q)**(k+3)
                      for s, r in row)
            assert expected == got
sl = [Q(1, 7), Q(3, 4)]
for x in sl:
    assert (x*x-sl[0]**2)*(x*x-sl[1]**2) == 0
assert (Q(1, 4)-sl[0]**2)*(Q(1, 4)-sl[1]**2) != 0
print("Differentiation: 40 exact identities, two slice zeros and a nonzero control")
