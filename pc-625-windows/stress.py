"""Independent transfer, atomic and power-law stress tests. Python standard library."""
from math import cos, sin, cosh, sinh, tanh, log, sqrt, pi, exp, fsum
from fractions import Fraction as F
from functools import lru_cache
from itertools import product


def simpson(f, limit, count=4096):
    dx = limit/count
    return dx/3 * fsum(f(i*dx)*(1 if i in (0, count) else (4 if i % 2 else 2))
                       for i in range(count+1))


def check_polynomial():
    tests = 0
    # single conjugate pair. No magnetization cap for a general point measure.
    for z, t in product([F(-1), F(-3, 5), F(0), F(3, 7), F(1)], [F(1, 11), F(1, 2), F(99, 100)]):
        p = (1-t*t)/(1-2*t*z+t*t)
        g = [1, z]
        for j in range(2, 32):
            g.append(2*z*g[-1]-g[-2])
        for j, c in product(range(1, 32), [1, 4]):
            q = t**j
            w = (1-q*q+2*sum(g[k]*(t**k-t**(2*j-k)) for k in range(1, j)))/(1+2*c*q+q*q)
            assert w == p*(1-(c+g[j])/(c+(q+1/q)/2))
            if c == 1:
                assert p*((1-q)/(1+q))**2 <= w <= p
            tests += 1
    print('exact pointwise residual tests', tests)


def check_chain():
    worst = 0.0
    for L, K in product([3, 8, 31], [0.0, 0.3, 1.7, 4.5]):
        for j in (1, L):
            # Ring zero angles via trace of 2x2 transfer matrix.
            cs = [2*(1-exp(-4*K))*cos(pi*(i+.5)/L)**2-1 for i in range(L)]
            for h in (0.0001, 1/L, 0.27, 2.0):
                v = sqrt(sinh(h)**2+exp(-4*K))
                r = (cosh(h)-v)/(cosh(h)+v)
                m = sinh(h)/v
                ml = m*(1-r**L)/(1+r**L)
                p = fsum(sinh(2*h)/(cosh(2*h)-z) for z in cs)/L
                assert abs(p-ml) < 5.e-12
                worst = max(worst, abs(ml-m)*cosh(j*h)**2 if j*h < 9 else 0)
                assert abs(ml-m) <= 1/cosh(j*h)**2 + 1.e-12
                assert log(1+r**L)/L <= (1-tanh(j*h))/j + 1.e-12
    print('ring transfer checks passed, max sampled scaled m difference %.6f' % worst)
    print('L=3 at K=5, L times the exact periodic pressure bias %.8f' % log(1+tanh(5)**3))


def moments(alpha, n):
    g = [1., -alpha]
    for k in range(1, n):
        g.append(((k-1)*g[-2]-2*alpha*g[-1])/(k+1))
    return g


@lru_cache(maxsize=None)
def wt(j, k):
    # Floating beta integrals, c=4. Cross-tested against direct h integration.
    a, b = 0., .1
    i, l = 1/k, 1/(2*j-k)
    tot = 0.
    for r in range(1, 300):
        tot += b*(i-l)
        a, b = b, b-a/10
        i *= r*j/(k+r*j)
        l *= r*j/(2*j-k+r*j)
    return tot


def U(j, g):
    return .5*log(10)/j - fsum(g[k]*wt(j, k) for k in range(1, j))


def S(n, g):
    return fsum(U(j, g) for j in range(n, 2*n))/n


def critical():
    # The test measures below are synthetic, not estimates of cubic exponents.
    H = simpson(lambda x: x/(4+cosh(2*x)), 25, 16384)
    print('limiting constants %.8f (ordered), %.8f (disordered, chi=1)' %
          (.25*log(10)*log(2), 1.5*H))
    for alpha in (0., 1/3, 1.):
        g = moments(alpha, 255)
        true = (0. if alpha == 0. else log(2) if alpha == 1. else
                simpson(lambda u: 3*u*u/sum(u**i for i in range(6)), 1.))
        def direct(h):
            t = exp(-2*h)
            q = t**j
            return 1-(1-q*q+2*sum(g[k]*(t**k-t**(2*j-k)) for k in range(1, j)))/(1+8*q+q*q)
        for j in (1, 2, 5, 9):
            assert abs(simpson(direct, 20, 16384)-U(j, g)) < 4e-9
        print('alpha %.6f | N, S_N-P, N^(1+alpha) D_N' % alpha)
        for n in (1, 4, 16, 32, 64):
            e = S(n, g)-true
            d = S(n, g)-S(2*n, g)
            assert 0 < d <= e <= 10*d and e <= 2.5/n
            assert .02 <= n*d/tanh(1/n)**alpha <= 10
            print('%3d %.9f %.9f' % (n, e, n**(1+alpha)*d))
        if alpha == 0:
            assert abs(n*d-.25*log(10)*log(2)) < .01
        if alpha == 1:
            assert abs(n*n*d-1.5*H) < .025
    # Show why a single-frequency extrapolation need not recover chi.
    atom = moments(1., 110)
    print('unsmoothed j^2 E_j at the alternating atom')
    for j in (100, 101):
        v = j*j*(U(j, atom)-log(2))
        print(j, '%.7f' % v, 'predicted parity limit %.7f' % ((4+(-1)**j)*H))
        assert abs(v-(4+(-1)**j)*H) < .005


if __name__ == '__main__':
    assert __debug__
    check_polynomial()
    check_chain()
    critical()
    print('all stress tests passed')
