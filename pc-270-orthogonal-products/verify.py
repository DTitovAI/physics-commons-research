"""Exact arithmetic for the scalar certificates in proof.md and defects.md."""
from fractions import Fraction as F
from itertools import permutations, product
from math import comb

def require(test, what):
    if not test:
        raise ArithmeticError(what)

def det(matrix):
    n = len(matrix)
    result = 0
    for perm in permutations(range(n)):
        term = (-1) ** sum(perm[i] > perm[j] for i in range(n) for j in range(i + 1, n))
        for i, j in enumerate(perm):
            term *= matrix[i][j]
        result += term
    return result

# Bookkeeping after applying the projective intersection theorem.
ranks = [2 if d - 1 + 2 >= 5 else 3 for d in range(5, 0, -1)]
holes = sum(5 - r for r in ranks)
N = 25 - 3 - holes - 1
require(ranks == [2, 2, 3, 3, 3] and holes == 12 and N == 9, "row count")
print("row ranks at most", ranks, "orthogonal products", holes, "remaining slots", N)
# Check the boundary failure example by exhausting the possible leading degrees.
for i, j in product(range(3), repeat=2):
    leading = [(k, l) for k in range(i+1) for l in range(j+1) if k+l == i+j]
    require(leading == [(i, j)], "convolution example")

M = comb(25, 2)
L = F(172322, 100000)
alpha = F(3, 2) - F(9, M)
require(L > F(3, M) and (L-F(3, M))**2 > alpha*(2-F(1, M)), "centered outer sum")
cut = F(1, 2) + F(4, M-6)
require(cut == F(151, 294), "conditional cutoff")
require((F(3,2)-F(3,M))**2 == alpha*(1+cut-F(1,M)), "centered equality")
print("outer factor <=", L, "conditional purity cutoff", cut)
for G, target in [
    (((2, 1, 0), (1, 1, 0), (0, 0, 0)), (66, 37, 19)),
    (((3, 0, 0), (0, 0, 0), (0, 0, 0)), (52, 42, 26))
]:
    H = [[(L-F(1,2))*(i == j) + F(1,2) - 4*L/9 - G[i][j]/(4*L)
          for j in range(3)] for i in range(3)]
    mins = [det([r[:k] for r in H[:k]]) for k in (1, 2, 3)]
    require(all(v > F(q, 100) for v,q in zip(mins, target)), "principal minors")
    print("leading minors", *mins)

U = F(1502822, 10**6)
prior = F(1502947, 10**6)
require(1/(2*L) < 1 and F(3,2)*(1-1/(2*L)) > 1, "active branch")
require((1+L)/3 - 1/(4*L) > 0, "monotone leading term")
def f(s, tail_slots):
    return ((1+L)/3 - 1/(4*L))*s*s + L/(tail_slots+1)*(s-1-s/(2*L))**2 - L
require(f(U, N) > F(2, 10**6), "strict bound")
require(f(U-F(1, 10**6), N) < 0, "smaller target must fail this scalar test")
require(f(U, 15) < 0 < f(prior, 15), "earlier tail count must fail at new target")
require(f(F(3,2), 1) < 0, "one remaining slot would still leave a gap")
print("f(U)", f(U,N))
print("controls with smaller U or old denominator", f(U-F(1,10**6), N), f(U,15))
# Independent affine lower support as in Solution.lean.
d = F(3, 50)
tangent = (1+L)*U**2/3 - (U+2*L*d/9)**2/(4*L) + L*(2*d*(U-1)-d*d)/9 - L
require(tangent > F(2,10**6), "affine tail test")
print("tangent lower bound at U", tangent)
old, new, end = 1/prior, 1/U, F(2, 3)
require(old < F(3327,5000) < new < end, "example inside the added interval")
print("old, example, new, PPT", old, F(3327,5000), new, end)
print("fraction of former gap removed", (new-old)/(end-old))
print("PASS: scalar checks only")
