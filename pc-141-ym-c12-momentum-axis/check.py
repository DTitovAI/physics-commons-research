"""Finite checks for the momentum-axis estimates. Standard library, Python 3.9+."""
from fractions import Fraction as Q
from math import comb, factorial, cos, exp, asinh, pi, sqrt, ceil, sin, cosh
from itertools import product

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def multiply(a, b):
    c = {}
    for i, u in a.items():
        for j, v in b.items():
            c[i + j] = c.get(i + j, 0) + u*v
    return c


def evaluate(a, z):
    return sum(c*z**n for n, c in a.items())


def chebyshev():
    a = {0: Q(1)}
    z = {0: Q(4, 3), -1: Q(-1, 6), 1: Q(-1, 6)}
    b = z
    for k in range(1, 45):
        assert max(b) == -min(b) == k and all(b[n] == b[-n] for n in b)
        assert evaluate(b, Q(1)) == 1
        assert evaluate(b, Q(-1)) == (Q(3)**k + Q(3)**-k)/2
        assert min(n+k+1 for n in b) == 1
        # The high-energy comparison, with z = exp(-E).
        for x in (Q(1, 14), Q(1, 40), Q(1, 1000)):
            assert abs(evaluate(b, x)) <= (1/(3*x))**k
        c = {n: 2*f for n, f in multiply(z, b).items()}
        for n, f in a.items():
            c[n] -= f
        a, b = b, c
    print("Chebyshev: 44 Laurent radii, padding, both endpoints and high-energy samples exact")


def cuts():
    count = 0
    for w, k in product(range(5), range(1, 14)):
        n = w+k+1
        for t, x, shift in product(range(7), range(-w, w+1), range(-k, k+1)):
            left = (-t, x+shift)
            right = (2*n+t, x+shift)
            assert sum(left) < n < sum(right)
            def flip(point):
                return n-point[1], n-point[0]
            u, v = flip(left), flip(right)
            assert u == (n-x-shift, n+t)
            assert (2*n-v[0], v[1]) == (n+x+shift, -n-t)
            assert u[0] >= 1 and 2*n-v[0] >= 1
            count += 1
    print("Both reflected cylinders:", count, "integer checks")


def exact():
    # Strict margins used in the proof, using a geometric tail for exp.
    def enclosure(x):
        s = sum(x**n/factorial(n) for n in range(15))
        return s, s + (x**15/factorial(15))/(1-x/16)
    e, upper = enclosure(Q(1))
    assert e > Q(8, 3) and upper < 3
    assert (1-1/e)**2/upper > Q(1, 9)
    assert 8/e**4 < Q(1, 6) and 1/(3*e) < Q(1, 6)
    assert enclosure(Q(3, 5))[1] < 2
    # For delta small, two bounded diagonals coexist with an unbounded ratio.
    delta = Q(1, 256)
    assert 2/(1+delta**4) < 2 and delta**-4 == 4294967296
    for k in range(1, 21):
        for lag in [1, 2, 15]:
            for z in [Q(1, 2), Q(7, 9), Q(16, 17)]:
                a = sum((-1)**j*comb(2*k, j)*z**(lag+j) for j in range(2*k+1))
                assert a == z**lag * (1-z)**(2*k)
    print("Rational margins, cancellation and 180 integer-lag identities passed")


def circle():
    r = Q(13, 14)
    for M in range(1, 31):
        # Laurent monomial U^M becomes z^(2M). A dropped factor of two fails.
        value = r**(2*M)
        assert value < r**M
        # Losing one difference in the time multiplier spoils the small tail.
        lag, z = M+3, Q(7, 8)
        assert z**lag * (1-z)**(2*M-1) == 8*z**lag * (1-z)**(2*M)
    for a, z in product((Q(-1), Q(-2, 3), Q(1, 2), Q(1)), (Q(0), r, -r)):
        assert (1-a*z)**2-(z-a)**2 == (1-a*a)*(1-z*z) >= 0
    print("Circle boundary identities and 60 dropped-degree or difference tests passed")


def stress():
    # Floating samples are regression checks only.
    for i in range(501):
        p = pi*i/500
        g = 2*asinh(abs(sin(p/2))/sqrt(3))
        free = 2*asinh(abs(sin(p/2)))
        assert p/pi <= g+1e-13 and g <= free+1e-13
        assert abs(cosh(g)-(4-cos(p))/3) < 1e-13
        for k in [1, 2, 5, 12]:
            for energy in (g, free, g+.7, 2.64, 8.0):
                x = (4-cosh(energy))/3
                a, b = 1., x
                for _ in range(1, k):
                    a, b = b, 2*x*b-a
                assert abs(b)*cosh(k*g)*exp(-k*energy) <= 1.000000001
    for s in [1e-6, .09, .7, 1, 1.3, 7, 100]:
        h = min(s, 1)
        a = lambda e: exp(-e/(2*s)) * (1-exp(-e))
        assert a(s) > h/3 and max(a(h/8), a(8*s)) < h/6
        for k in (1, 4, 13, 80):
            M = ceil(12*k/h)
            assert 5*(M-1)*h/(100*k) <= .600000001
    print("501 free-field momenta, mixed factors and small/large scale regressions passed")


if __name__ == "__main__":
    chebyshev()
    cuts()
    exact()
    circle()
    stress()
