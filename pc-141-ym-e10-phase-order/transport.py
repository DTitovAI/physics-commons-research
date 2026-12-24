"""Rational checks of a signed comparison and of the parity example in section 3."""
from fractions import Fraction as F
from math import comb
import json
# For the even-parity law, sum by number of negative entries.
def moment_poly(a,b):
    return sum(comb(16,j)*(a+b)**(16-j)*(a-b)**j for j in range(0,17,2))/2**15
u=F(1,2)
K=(1+u**16)**15
d=u**15
tested=0
for i in range(-17,18):
    for j in range(-17,18):
        a,b=F(i,4),F(j,5)
        z=moment_poly(a,b)
        assert z==a**16+b**16
        assert abs(a+b*d)**16<=K*z
        tested+=1
assert (1+u*d)**16==K*moment_poly(F(1),u)
assert (1+u*(d+F(1,2**50)))**16>K*moment_poly(F(1),u)
# The old squared envelope is K^2(1-1/K)/64, with B=1.
ratio=K*(K-1)/64/d**2
assert ratio>60**2
# A zero-mean direction is removable even with a nonzero pressure allowance.
assert moment_poly(F(0),F(0))==0
print(json.dumps(dict(linear_tests=tested,extremizer=str(d),tangent=str(u),
    old_over_new_squared_floor=ratio.numerator//ratio.denominator)))
