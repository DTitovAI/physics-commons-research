"""Exact finite Fourier test for the invariant-line obstruction, equation (8)."""
from fractions import Fraction as F
from itertools import product


def times(a, b):
    p, q = a
    s, t = b
    return p*s-q*t, p*t+q*s


def invariant_flux(cy, cz, sign, offset):
    # Keys are the frequencies of y and z. Complex numbers use rational pairs.
    w = [{}, {}, {}]
    for i, ky, kz, trig in [(0,1,0,'cos'), (0,1,1,'sin'),
                            (1,0,1,'cos'), (2,1,0,'sin')]:
        for eps in [-1, 1]:
            w[i][eps*ky, eps*kz] = ((F(sign, 2), 0) if trig == 'cos'
                                     else (0, -eps*F(sign, 2)))
    for i in range(3):
        w[i][0,0] = (F(offset[i]), F(0))

    def mult(p):
        # Only the first frequency in each variable occurs in a surviving triad.
        y, z = map(abs, p)
        assert y <= 1 and z <= 1
        return cy**y * cz**z

    def wave(j, k):
        return ((0,) + k)[j]

    for k in set().union(*w):
        for part in (0,1):
            assert sum(wave(i,k)*w[i].get(k,(0,0))[part] for i in range(3)) == 0

    re, im = F(0), F(0)
    for i, j in product(range(3), repeat=2):
        for k, p, q in product(w[i], w[i], w[j]):
            if any(sum(t) for t in zip(k,p,q)):
                continue
            coeff = wave(j,k)*mult(k)*(mult((-k[0],-k[1])) - mult(p)*mult(q))
            # Minus the differentiated mode times the covariance. The
            # factor -i maps (a,b) to (b,-a).
            a,b = times(w[i][k], times(w[i][p], w[j][q]))
            re += coeff*b
            im -= coeff*a
    assert im == 0
    return re


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    moments = [F(0), F(1,17), F(1,3), F(1,2), F(2,3), F(31,32), F(1)]
    cases = 0
    for y, z, sign, shift in product(moments, moments, (1,-1),
                                     [(0,0,0), (-1,-1,0), (4,-6,3)]):
        value = invariant_flux(y,z,sign,shift)
        assert value == sign*y*y*(1-z*z)/4
        if y>0 and z<1:
            assert sign*value>0
        cases += 1
    print('Exact Fourier covariance checks', cases)
    c = F(1,2)
    print('Isotropic first moment 1/2, anchored flux', invariant_flux(c,c,1,(-1,-1,0)))
    print('Sign reversal, constant shifts, anisotropic and limiting moments verified.')
