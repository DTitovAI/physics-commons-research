"""Finite checks of the spherical-mean identities. Python 3.9+, standard library."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial as fac, prod


def series(d, k, n, deg):
    a = [Q(1)]
    for j in range(deg):
        a.append(a[-1] * Q((j + k - n) * (j + k + n + d - 1),
                            (j + 1) * (j + 2*k + d - 1)))
    return a


def radial_ode(d, k, s, deg):
    # Direct coefficient of u^(k+j) in Delta/4 plus s(s+d-1).
    a = series(d, k, s, deg + 1)
    for j in range(-1, deg + 1):
        m = k + j
        at_j = a[j] if j >= 0 else 0
        larger = ((m + 1)*m + (d - 1)*(m + 1) - k*(k + d - 2)) * a[j+1]
        diagonal = (-m*(m-1) - d*m + s*(s+d-1)) * at_j
        assert larger + diagonal == 0


def value(a, u):
    return sum(x * u**j for j, x in enumerate(a))


@lru_cache(None)
def moment(d, k, b, t, v):
    # Direct unit-sphere moments, no eigenvalue or recurrence here.
    # E[(y1 conj(y2))^k |y0|^(2b)] / (x1 conj(x2))^k.
    # L random factors each side. Pair with projector I-xx*, divided
    # by the rising factorial (d-1)_L. Only 0-to-0 pairs can use I.
    total = Q(0)
    B = k + b
    for L in range(B + 1):
        block = Q(0)
        for r in range(min(b, L)+1):
            count = comb(b, r)**2 * fac(r) * comb(B-r, L-r)**2 * fac(L-r)
            block += (-1)**(L-r) * count * t**(b-r)
        total += block * v**L * (1-v)**(B-L) / prod(range(d-1, d-1+L))
    return total


def check():
    calls = 0
    ode = 0
    for d in (3, 4, 5, 8, 13):
        for k in range(8):
            for s in (Q(-5, 3), Q(1, 7), Q(29, 4), 0, k, k+3):
                radial_ode(d, k, s, 25)
                ode += 1
            for n in range(k, 8):
                a = series(d, k, n, n-k+1)
                assert a[-1] == 0 and a[-2] != 0
                a.pop()
                powers = [sum(a[j]*comb(j,b)*(-1)**b for j in range(b,len(a)))
                          for b in range(len(a))]
                for t in (Q(1, 9), Q(1, 2), Q(8, 11)):
                    for v in (Q(0), Q(1, 8), Q(1, 3), Q(d-1, d), Q(1)):
                        left = sum(c * moment(d, k, b, t, v) for b, c in enumerate(powers))
                        right = value(a, 1-t) * value(series(d, 0, n, n), v)
                        assert left == right, (d,k,n,t,v,left,right)
                        calls += 1
    # A common radius mixture with an exact zero multiplier inside the cap.
    z = value(series(3,0,3,3), Q(1,3))
    w = -z/(1-z)
    assert 0 < w < 1 and w + (1-w)*z == 0
    print("ODE series (through coefficient 25):", ode)
    print("Sphere moments vs radial formula:", calls)
    print("d=3, n=3: exact zero for mass", w, "at v=0 and", 1-w, "at v=1/3")
    print("Finite rational checks passed. The analytic and measure-theoretic steps require review.")


if __name__ == "__main__":
    check()
