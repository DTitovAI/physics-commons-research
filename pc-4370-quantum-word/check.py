"""Exact qubit and word checks plus numerical entropy diagnostics. Standard library."""
from itertools import product
from math import comb, sqrt, log2
from fractions import Fraction as F

assert __debug__
Z = (1, 0, 0, -1)
X = (0, 1, 1, 0)
signs = (-1, 1)


def alice(a, b, w, bit):
    return tuple((w if bit else 1)*(a*z + (1-2*bit)*b*x)
                 for z, x in zip(Z, X))


def bell(M, B):
    # Phi+ has expectation tr(M^T B)/2.
    return F(sum(x*y for x, y in zip(M, B)), 2)


def matrix_and_word_test(k, r, use_always=False):
    # Keep the common divisor L(r) of the Alice observables symbolic.
    a, b = 1-r, r
    L2 = a*a + b*b
    words = list(product(signs, repeat=k))
    m = k if use_always else int(r*k)
    accepted_count = sum(comb(k, d) for d in range(m+1))
    eta = F(sum(d*comb(k, d) for d in range(m+1)), k*accepted_count)
    corr = (1-eta)*a+eta*b
    assert corr >= L2
    for w in signs:
        for bit in (0, 1):
            M = alice(a, b, w, bit)
            assert M[0]+M[3] == 0 and M[1] == M[2]
            assert M[0]**2 + M[1]**2 == M[3]**2 + M[2]**2 == L2
            assert M[0]*M[1]+M[1]*M[3] == 0
    cases = 0
    for y in words:
        keep = [w for w in words if sum(u != z for u, z in zip(w, y)) <= m]
        assert len(keep) == accepted_count
        for i, bit, j in product(range(k), range(2), range(k)):
            total = 0
            for w in keep:
                M = alice(a, b, w[i], bit)
                B = Z if y[j] == w[j] else X
                assert M[0]+M[3] == B[0]+B[3] == 0
                total += bell(M, B) if i == j else F((M[0]+M[3])*(B[0]+B[3]), 4)
            assert total == accepted_count * corr * (y[j]**bit) * (i == j)
            cases += 1
    print('k', k, 'r', r, 'p', F(accepted_count,2**k), 'eta', eta,
          'visibility squared before thinning', corr*corr/L2, 'tests', cases, 'OK')


def h(u):
    if u == 0 or u == 1:
        return 0.
    return -u*log2(u)-(1-u)*log2(1-u)


def f(w):
    return 1. if 2*w*w <= 1 else h((1-sqrt(2*w*w-1))/2)


def entropy_tests():
    grid = [f(i/4096) for i in range(4097)]
    assert all(x >= y-1e-13 for x, y in zip(grid, grid[1:]))
    assert all(x+z <= 2*y+1e-12 for x, y, z in zip(grid, grid[1:], grid[2:]))
    assert 3**6 > 2**9
    assert 7**896 < 2**1033 * 5**640
    assert F(79,100)**2 < F(10,16) and F(29,49) < F(77,100)**2
    assert (256*F(79,100)-2)/257 > F(77,100)
    assert F(255,256)**8 > F(1,2)
    print('total variation distance constants OK')
    for i in range(257):
        u = i/256
        L = sqrt(u**2+(1-u)**2)
        assert abs(h(u)-f(L)) < 1e-12
        for j in range(257):
            x = j/128-1
            assert u*sqrt((1+x)/2)+(1-u)*sqrt((1-x)/2) <= L+1e-14
    print('entropy grid and 66049 Cauchy cases OK')
    R = 1-h(.25)
    print('v=sqrt(10)/4, exact limiting rate displayed numerically', format(R,'.10f'))
    for k in (16, 32, 64, 128, 256, 512, 1024):
        m = k//4
        ball = sum(comb(k,j) for j in range(m+1))
        # Integer lower bound for the type and the upper bound from (1).
        assert (k+1)*comb(k, m)*m**m*(k-m)**(k-m) >= k**k
        assert ball**4 * 3**(3*k) <= 2**(8*k)
        rate = 1-log2(ball)/k
        assert R-1e-12 <= rate <= R+log2(k+1)/k+1e-12
        N = 2**(k//8)//3
        assert 3*N <= 2**(k//8)
        print('k', k, 'ball rate', format(rate,'.10f'), 'local copies through', N)
    # Conditional bit entropies can be dependent after success. Accept
    # on the two equal-bit words and keep a constant Alice state.
    success = [(a,b) for a,b in product(signs, repeat=2) if a == b]
    joint = log2(len(success))
    separate = sum(h(sum(w[i] == 1 for w in success)/len(success)) for i in (0,1))
    assert joint == 1 < separate == 2 and 2-joint == log2(4/len(success))


if __name__ == '__main__':
    for r in (F(0), F(1,4), F(3,10), F(1,2)):
        matrix_and_word_test(4, r, r == F(1,2))
    matrix_and_word_test(5, F(1,4))
    entropy_tests()
