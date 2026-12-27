"""Check low-order resonances and support/scale inequalities. No floating point."""
from fractions import Fraction as F

assert [a for a in range(3) if 2*a-2==1] == []
assert [(a,3-a) for a in range(4) if 2*a-3==1] == [(2,1)]
assert sum(2*(m+1) for m in range(4)) == 20
# Core roots cannot enter a taper, even on the enlarged parameter domain.
assert F(1,2)**2 - F(2,16) > 0
for k in range(1,17):
    size = 2**(k+1)-1
    assert sum(2**i for i in range(k+1))==size
    gap = F(1,2*(2*size+1))
    assert F(1,2)+2*size*gap < 1
for j in range(1,81):
    d = F(1,2**j)
    assert d/2 + 3*d/64 < d - 3*d/32
for m in range(21):
    for q in range(21):
        j=2*(m+q+4)
        assert j*j-(j+4)*m-j*q > 0
        assert 2*j+1-m-q > 0
assert [5-i for i in range(4)] == [5,4,3,2]
assert [4-i for i in range(4)] == [4,3,2,1]
print('Jet dimensions, resonance, taper exclusion and scaled supports OK')
print('Parameter flatness exponent checks through orders m,q = 20 OK')
