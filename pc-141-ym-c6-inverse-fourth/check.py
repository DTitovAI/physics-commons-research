"""Finite checks for the analytic argument. Python 3.9+, no packages."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import cos, sin, pi, exp, isclose

axes = range(4)
edges = list(combinations(axes, 2))
unit = [tuple(int(i == j) for i in axes) for j in axes]


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def matmul(a, b):
    return [[sum(u*v for u, v in zip(r, c)) for c in zip(*b)] for r in a]


def rank(m):
    a = [list(map(Q, row)) for row in m]
    j = 0
    for k in range(len(a[0])):
        pivot = next((r for r in range(j, len(a)) if a[r][k]), None)
        if pivot is not None:
            a[j], a[pivot] = a[pivot], a[j]
            a[j] = [v / a[j][k] for v in a[j]]
            for r in range(j+1, len(a)):
                a[r] = [u-a[r][k]*v for u, v in zip(a[r], a[j])]
            j += 1
    return j


def cycles():
    for i in axes:
        lap = [[0]*6 for _ in edges]
        for j, k in product(axes, repeat=2):
            if len({i, j, k}) != 3:
                continue
            a, b = [edges.index(tuple(sorted([z, k]))) for z in [i, j]]
            for p, q in [(a, b), (b, a)]:
                lap[p][p] += 1
                lap[p][q] -= 1
        assert all(sum(row) == 0 and row[j] == 2 for j, row in enumerate(lap))
        for ev, num in [(0, 1), (1, 2), (3, 2), (4, 1)]:
            assert rank([[x-ev*(k == j) for k, x in enumerate(row)]
                         for j, row in enumerate(lap)]) == 6-num
    assert 12*(12+1)+1 == 157
    assert Q(157*8, 128**2) < Q(1, 4)
    print("Exact orientation Laplacians: 4, eigenvalues 0 1 1 3 3 4. Absorption OK.")


def cuts():
    # Periods L(1,1), L(1,-1) require both sum and difference divisible by 2L.
    for L in (4, 6, 8, 12):
        for x, y in product(range(2*L), repeat=2):
            if (x-y) % L == 0:
                dx, dy = y-x, x-y
                assert (dx+dy) % (2*L) == (dx-dy) % (2*L) == 0
        assert (L//2) % L != 0
    cnt = 0
    for i, j in ((u, v) for u, v in product(axes, repeat=2) if u != v):
        for p in edges:
            face = {tuple(0 for _ in axes), unit[p[0]], unit[p[1]],
                    add(unit[p[0]], unit[p[1]])}
            for n in (64, 128, 256):
                def theta(x):
                    y = list(x)
                    y[i], y[j] = n-x[j], n-x[i]
                    return tuple(y)
                for t in (0, 2*n):
                    lo = {add(x, tuple(t*z for z in unit[i])) for x in face}
                    hi = {add(x, unit[j]) for x in lo}
                    assert {theta(x) for x in hi} == {sub(theta(x), unit[i]) for x in lo}
                    a = lo | hi
                    b = {theta(x) for x in a}
                    assert all((x[i]+x[j]-n)*(1 if t else -1) > 0 for x in a)
                    spans = [(min(x[i] for x in s), max(x[i] for x in s)) for s in (a, b)]
                    spans.sort()
                    (l, r), (u, v) = spans
                    m = round(Q(l+r+u+v, 4))
                    assert r < m < u
                    assert all(abs(abs(2*m-x-y)-n) <= 3 for x, y in spans)
                    cnt += 1
    print("Tilted seams checked. Exact reflected difference supports:", cnt)


def fourier():
    # Test the two sums derived by geometric expansion against direct summation.
    n = 0
    for L in (9, 16, 33, 64):
        for lam in (0., 0.05, 0.44, 0.9, 0.999, 1.):
            a = [0.] + [lam**(h-1) + lam**(L-h-1) for h in range(1, L)]
            vals = [sum(v*cos(h*2*pi*j/L) for h, v in enumerate(a))
                    for j in range(L//2+1)]
            for j in range(len(vals)-1):
                r, s = 2*pi*j/L, 2*pi*(j+1)/L
                def den(x):
                    return (1-lam)**2+4*lam*sin(x/2)**2
                expected = (2*(1-lam**L)*(1-lam**2)*(cos(r)-cos(s))/(den(r)*den(s))
                            if lam < 1 else 2*L*int(j == 0))
                assert isclose(vals[j]-vals[j+1], expected, abs_tol=1e-9)
                n += 1
    print("Finite transfer Fourier differences incl. endpoints (floating point):", n)


def losses():
    n = 0
    for t in (4, 8, 16, 32, 64, 256, 1024, 4096):
        for lam in [0.] + [1.-2.**(-k) for k in range(1, 26)]:
            for z in (1., 1.25, 1.5, 1.75, 2.):
                r = z/t
                d = lambda u: (1-lam)**2+4*lam*sin(u/2)**2
                rhs = 4*(1-lam**2)*sin(1.5*r)*sin(.5*r)/(d(r)*d(2*r))
                assert 0 <= t*lam**(t-1)*(1-lam**t) <= 1000*rhs
                if t >= 128:
                    assert t**2*(1-lam)**2*lam**(t//2-3-2) <= 100*lam**(t//8-1)
                n += 1
    print("Time and frequency loss samples (floating point):", n)
    # Coordinatewise decreasing non-product density. Exact dyadic telescoping.
    f = lambda k: 1/(1+sum(z*z for z in k)+max(k)**2)
    for x in (1, 2):
        for y in product((0, 1, 5, 8), repeat=3):
            v = (x,)+y
            pts = [tuple(Q(z, 2**j) for z in v) for j in range(4, 14)]
            tot = 0
            for a, b in zip(pts, pts[1:]):
                assert 0 <= f(b)-f((a[0],)+b[1:]) <= f(b)-f(a)
                tot += f(b)-f(a)
            assert tot == f(pts[-1])-f(pts[0]) <= 1
    print("Exact dyadic telescoping samples: 128")


def parity():
    # Negative reflected tangential data with arbitrary odd coefficients.
    for h in range(1, 40):
        coeff = [Q(100)] + [Q((j%5)-2 if j%2 else -1, 1+j*j) for j in range(1, 2*h+1)]
        for u in (Q(-4, 5), Q(-1, 10), Q(0), Q(63, 65)):
            def value(x):
                c = [1, x]
                for _ in range(2, len(coeff)):
                    c.append(2*x*c[-1]-c[-2])
                return sum(a*b for a, b in zip(c, coeff))
            assert value(1)+value(-1) <= value(u)+value(-u)
    print("Even-index filtering with arbitrary odd coefficients (exact): 156")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cycles()
    cuts()
    fourier()
    losses()
    parity()
