"""Exact arithmetic for the BCC and square-lattice consequences."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import sqrt


def check_bcc():
    t = ((0,1,1),(1,0,1),(1,1,0))
    modes = {tuple(sum(row[i]*n[i] for i in range(3)) for row in t)
             for n in product(range(-5,6), repeat=3)}
    small = {v for v in product(range(-3,4), repeat=3)
             if sum(v)%2==0 and sum(y*y for y in v)<=10}
    assert small <= modes
    counts = Counter(sum(y*y for y in v) for v in small)
    assert counts == {0:1, 2:12, 4:6, 6:24, 8:12, 10:24}
    assert 2*len(small) >= 137
    # sqrt(10)+sqrt(3)<5 by squaring twice.
    assert 25-13>0 and (25-13)**2 > 4*30
    # sqrt(50)+1/2<8, 5+1/2<6.
    assert F(15,2)**2>50 and 5+F(1,2)<6
    nl,nu,dl,du = 15**3,11**3,42,30
    loss = F(1, (2*nu+nl)*nu*nl*4**(du+dl))
    assert loss > F(1,2**180)
    r = F(2+F(3,1000),2-F(3,1000))
    e = F(1,2**180)
    assert r == F(2003,1997)
    assert (r*r-e)/(1-e) > r*r
    assert r-1/r > F(3,1024) and 0<e<F(1,2)
    print('FCC shells',sorted(counts.items()),'uniform field-loss bound > 2^-180')


def check_square():
    f, loss = F(17,50), F(1,10)
    # (4/5)(1-f-sqrt(5f(1-f)/4)) > loss.
    s = 1-f-loss*F(5,4)
    assert s>0 and s*s > F(5,4)*f*(1-f)
    # f-sqrt(f(1-f))/2 > loss, monotonically in the squared comparison.
    assert f>loss and (f-loss)**2 > f*(1-f)/4
    assert 2*(f-loss) - (1-2*f)/4 > 0
    assert (2-loss)/(1-loss) == F(19,9)
    print('square first common gap: zero-width limiting index floor',sqrt(19)/3)
    print('comparison from the empty lattice',sqrt(2))


if __name__ == '__main__':
    check_bcc()
    check_square()
