"""Finite diagnostics for proof.md. Python 3.9+, no packages."""
from fractions import Fraction as F
from itertools import product
from math import floor, ceil, gcd, sqrt, pi
from cmath import exp

def offsets(x,h):
    return floor(x+h) - ceil(x-h) + 1 - int(x.denominator == 1)

def rational():
    count = 0
    for A,B in product(range(1,26),repeat=2):
        if gcd(A,B) != 1: continue
        residues = [F(j*A,B) for j in range(1,B+1)]
        for t in (F(1,7), F(1), F(3,2), F(5,3), F(1,B), F(23,B), F(1,2*B)):
            s = sum(offsets(r,t) for r in residues)
            assert s == 2*floor(B*t) and s <= 2*B*t
            count += 1
    print('rational cycles, zero removed, endpoints retained',count)

def index():
    # Axis orbits on an irrational ellipsoid. mu_i(k) = n-1+2 sum floor(k P_i/P_j).
    for n in range(2,8):
        periods = [sqrt(p) for p in (2,3,5,7,11,13,17)[:n]]
        orbits = sorted((k*p,i,k) for i,p in enumerate(periods)
                        for k in range(1,1001) if k*p<1200)
        for j,(a,i,k) in enumerate(orbits,1):
            mu = n-1+2*sum(k if i==l else floor(a/p) for l,p in enumerate(periods))
            assert mu == n-1+2*j
            assert abs(mu-2*a*sum(1/p for p in periods)) <= n-1+1e-9
    print('irrational ellipsoid ordering checked for n = 2,...,7')

def coefficient():
    # Error check for geometric sums over one all-alternating class.
    # Distinct 2-adic valuations avoid collisions between odd progressions.
    primes = [3,6,12,8]
    P = max(primes)
    xi = 1/(2*P)
    T = 2*3*6*12*8
    a = sorted(q*k for q in primes for k in range(1,T//q+1,2))
    assert len(a) == len(set(a))
    z = sum(exp(-2j*pi*xi*s) for s in a)/T/(2j*pi*xi)
    assert abs(z + 1/(2j*pi)) < 1e-10
    print('one-class Fourier magnitude',format(abs(z),'.12f'))

if __name__=='__main__':
    rational()
    index()
    coefficient()
