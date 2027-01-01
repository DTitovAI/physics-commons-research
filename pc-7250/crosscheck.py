"""Direct rational-grid stress tests, independent of the recursive cutoffs."""
from fractions import Fraction as F
from math import isqrt
assert __debug__

# Probe the actual irrational centers with exact squared inequalities.
trials = 0
for n in (64,177,513,1025):
    for j in range(1,min(n//16,21)):
        for K in (2,7,41,100):
            W = 16*n*n*K*K
            for q in range(2,K+1):
                h = isqrt(2*j*j*q*q)//n
                assert ((h*W+q)*n)**2 < 2*(j*q*W)**2
                assert (((h+1)*W-q)*n)**2 > 2*(j*q*W)**2
                trials += 1
print('Irrational center checks',trials)

# A rational, finitely smooth test bump permits independent quadrature.
# g = d/ds [s(1-s^2)^4], integral zero, support [-1,1].
def g(s):
    return (1-s*s)**3*(1-9*s*s) if abs(s)<1 else 0
def total(c,w,n):
    return sum(g((F(j,n)-c)/w) for j in range(1,n))
# g decreases from 1 to its minimum at 1/sqrt(3), then increases to 0.
# Positive half variation is 1 + 2*16/27.
V = 2*(1+F(32,27))
assert 1-F(12,3)+F(30,5)-F(28,7)+F(9,9) == 0
cases = 0
for c,w in [(F(1,8),F(1,32)),(F(2,9),F(1,17)),(F(3,17),F(1,100))]:
    for n in list(range(2,110))+[200,400,800,1600]:
        s = total(c,w,n)
        # g'' = -24 + 360*s^2 - 840*s^4 + 504*s^6 on (-1,1).
        # Integrate each absolute monomial on both halves.
        assert 2*(24 + F(360,3) + F(840,5) + F(504,7)) == 768
        assert abs(s) <= min(V, F(768,n)/w)
        cases += 1
    assert abs(total(c,w,1600)) < F(1,100)
print('Direct finite quadratures on test bumps',cases)
# A rational area shrink 1/2 fails grid avoidance once order n is protected.
for n in range(32,151):
    c,w = F(2,n), F(1,20*n)
    assert total(c,w,n)==1 and total(c/2,w/2,n)==1
print('Negative control with rational shrink detected on 119 grids')
