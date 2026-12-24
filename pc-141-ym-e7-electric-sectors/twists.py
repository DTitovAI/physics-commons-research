"""Center shifts, twisted difference complexes and determinant checks. Python 3."""
from itertools import product, combinations
from math import sin, pi, prod, isqrt
from functools import lru_cache
import json
assert __debug__


def det(rows):
    # Integer elimination, as in my earlier SU(2) tree check.
    a = [row[:] for row in rows]
    d, sign = 1, 1
    for i in range(len(a)):
        j = next((k for k in range(i, len(a)) if a[k][i]), None)
        if j is None:
            return 0
        if j != i:
            a[i], a[j], sign = a[j], a[i], -sign
        t = a[i][i]
        for j in range(i+1, len(a)):
            for k in range(i+1, len(a)):
                a[j][k], rem = divmod(a[j][k]*t-a[j][i]*a[i][k], d)
                assert not rem
        d = t
    return sign*d


# Integer action of 1, omega, omega^2 on the basis 1,omega.
omega = [((1, 0), (0, 1)), ((0, -1), (1, -1)), ((-1, 1), (-1, 0))]


def laplacian(L, t):
    v = prod(L)
    pts = list(product(*(range(m) for m in L)))
    mat = [[0]*(2*v) for _ in range(2*v)]
    for j, x in enumerate(pts):
        for i in range(4):
            for way in [-1, 1]:
                nxt = x[i]+way
                shift = way*t[i] if not 0 <= nxt < L[i] else 0
                y = x[:i]+(nxt % L[i],)+x[i+1:]
                k = pts.index(y)
                for m in range(2):
                    mat[2*j+m][2*j+m] += 1
                    for h in range(2):
                        mat[2*j+m][2*k+h] -= omega[shift % 3][m][h]
    squared = det(mat)
    out = isqrt(squared)
    assert out*out == squared
    if any(t):
        predicted = prod(4*sum(sin(pi*(k[i]+t[i]/3)/L[i])**2 for i in range(4)) for k in pts)
        assert out > 0 and abs(predicted/out-1) < 5e-12
    else:
        assert out == 0
    return out


laplacian = lru_cache(None)(laplacian)


def modes(w):
    return [(r,)+tuple((s*x) % 3 for x in w)
            for r, s in product(range(3), repeat=2) if r or s]


def check_twist(w):
    j = next(i for i in range(3) if w[i])
    p = w[j]
    # U is clock, V_j is shift to the power p. A remaining word
    # is a monomial clock^a shift^b times a central scalar.
    counts = []
    for i in range(3):
        if i != j:
            choices = [c for c in product(range(3), repeat=3)
                       if c[1] == w[i] and c[0]*p % 3 == 0]
            assert all(c[0] == 0 for c in choices)
            counts.append(len(choices))
    assert prod(counts) == 9
    assert len(set(modes(w))) == 8 and all(map(any, modes(w)))


# Verify covariant derivative identities independently over a prime field
# with an order-three unit. Reversal uses inversion, not matrix transpose alone.
def complex_check(L, t, prime=1009):
    u = next(x for x in range(2, prime) if pow(x, 3, prime) == 1)
    pts = list(product(*(range(m) for m in L)))
    v = len(pts)

    def mul(A, B):
        return [[sum(x*y for x, y in zip(row, col)) % prime for col in zip(*B)] for row in A]

    def operators(sign):
        G = [[0]*v for _ in range(4*v)]
        D = []
        for i in range(4):
            for r, x in enumerate(pts):
                y = x[:i]+((x[i]+1) % L[i],)+x[i+1:]
                w = (sign*t[i]) % 3 if x[i] == L[i]-1 else 0
                G[i*v+r][pts.index(y)] += pow(u, w, prime)
                G[i*v+r][r] -= 1
        for i, j in combinations(range(4), 2):
            for r in range(v):
                row = [0]*(4*v)
                row[j*v:(j+1)*v] = G[i*v+r]
                row[i*v:(i+1)*v] = [-a for a in G[j*v+r]]
                D.append(row)
        return G, D
    G, D = operators(1)
    H, E = operators(-1)
    assert not any(any(row) for row in mul(D, G))
    A, B, C = mul(list(zip(*H)), G), mul(G, list(zip(*H))), mul(list(zip(*E)), D)
    for i, j in product(range(4*v), repeat=2):
        assert (B[i][j]+C[i][j]) % prime == (A[i % v][j % v] if i//v == j//v else 0)


shapes = [(1, 1, 1, 1), (1, 2, 1, 3), (2, 2, 2, 2), (3, 2, 2, 2)]
tests = list(product(range(3), repeat=3))[1:]
for w in tests:
    check_twist(w)
for L in shapes:
    assert laplacian(L, (0, 0, 0, 0)) == 0
    values = {}
    for w in tests:
        value = prod(laplacian(L, t) for t in modes(w))
        assert isqrt(value)**2 == value > 0
        if L[1] == L[2] == L[3]:
            wt = sum(bool(a) for a in w)
            assert value == values.setdefault(wt, value)
    if L == shapes[0]:
        for h in [1, 2, 3]:
            assert values[h] == 3**8*h**2*(1+h)**4
for L in shapes[:3]:
    for t in modes((1, 0, 2)):
        complex_check(L, t)
print(json.dumps(dict(twists=len(tests), shapes=len(shapes), normal_complex_checks=24,
                      distinct_laplacians=laplacian.cache_info().currsize,
                      single_site_determinants=[3**8*h**2*(1+h)**4 for h in (1, 2, 3)])))
