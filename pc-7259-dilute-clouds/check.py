"""Finite checks for PC-7259. Exact arithmetic, no external packages."""
from fractions import Fraction as Q
from math import comb


def moments(n, k):
    # Integral_0^1 r^k (1-r^2)^n dr, once by expansion and once by recursion.
    x = sum(Q((-1)**i * comb(n, i), k + 2*i + 1) for i in range(n+1))
    y = Q(1, k+1)
    for j in range(1, n+1):
        y *= Q(2*j, k+1+2*j)
    assert x == y and x > 0
    return x


def trial(m):
    # Test profiles proportional to (1-|x|^2)_+^m, p=4, theta=1/2.
    # All radial integrals are normalized by A, with 4*pi cancelled.
    A = moments(m, 2)
    coeff = [Q((-1)**i * comb(m, i), 2*i+3)/A for i in range(m+1)]
    assert sum(coeff) == 1
    direct = sum(c*moments(m, 2*i+4)/A for i,c in enumerate(coeff))
    # Independent comparison by integrating the square of the enclosed mass,
    # including the exterior region.
    field = (1 + sum(c*d/(5+2*i+2*j) for i,c in enumerate(coeff)
                     for j,d in enumerate(coeff)))/2
    assert direct == field
    G = m*m*moments(m-2, 4)/A
    # Upper estimates use 4*pi > 12 and B4 >= 1/2 by unit-ball support.
    H = Q(m**4, 12)*moments(2*m-4, 6)/A**2
    B5_cubed = moments(5*m//3, 2)**3 / (144*A**5)
    assert B5_cubed < 10**3
    print("radial power", m, "D", direct, "G", G)
    last = None
    for w in (2, 4, 8, 16, 32):
        K = w**3
        # Newton's theorem gives exact pair costs for disjoint radial clouds.
        # Use only the spacing bound for the two largest configurations.
        cross = (sum(Q(K-j, K**3*(K+2)*j) for j in range(1,K))
                 if K <= 512 else Q(1, 2*K**2))
        if K <= 64:
            assert cross == sum(Q(1, K**3*(K+2)*(j-i))
                                for i in range(K) for j in range(i+1,K))
        assert 0 < cross <= Q(1, 2*K**2)
        D = direct/K**2 + cross
        # Upper bounds on the four normalized integrals in the proof.
        vals = [2*w**4*D, 2*G/w**2, Q(20,w**4), 2*H/w**20]
        if last is not None:
            assert all(0 < x < y for x,y in zip(vals, last))
        last = vals
    assert sum(last) < Q(1, 9)
    print("K=32768: sum of normalized D,G,B5,H bounds below 1/9")


def scaling():
    for p in [Q(301,100), Q(4), Q(17,3), Q(19), Q(100)]:
        for theta in [2/p, (1+p/2)/p]:
            assert 0 < theta < 1 and 2 <= p*theta <= 1+p/2
            assert 1+3-p-3*p*theta < 0
            assert Q(16,3)-p-4*p*theta < 0
    assert 4-2*(1+3*Q(1,3)) == 0
    assert 4-2*(1+3*Q(1,2)) == -1
    print("10 endpoint tests and critical homogeneities passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    scaling()
    for m in (6, 12):
        trial(m)
    print("Finite radial and scaling checks passed. No UEG limit is computed.")
