"""Exact rational slack checks for Sections 2 to 8. Python 3, no dependencies."""
from fractions import Fraction as R
from math import gcd
import sys

assert __debug__
q = lambda x: R(str(x))
k, A = R(1, 512), R(1, 8)
D = 400**2
assert 2*(46*4+1)+1 < 400
assert 10**7-5*D > 0
# Global minimum -2 of W is at 1/4.
assert -4-8*k*R(7,4)**2 > -5
assert k*(35**2-40**2)/2 > -5
wp = lambda r: (r-R(1,4))/r**3
assert wp(q(1.5))-8*k*q(1.5) > 0
assert A**2 * 8*k == R(1,4096)
assert (R(1,64)+R(1,256))**2 < q(.001)
assert R(1,64)+R(1,256) < q(.02)
assert 2*k*R(1,16)**2 == R(1,65536)
assert 2*A+R(1,16) < q(.32)
assert q(.32)+2*q(1.42) < 4
assert 2*(40-2*q(.32))**2 > (46+2*q(1.42))**2
assert q(.501)+q(.001)+q(.001)+q(.006) < q(.51)
assert q(.499)-q(.001)-q(.006) > q(.49)
print("Core, contacts, centre wave and energy margins: PASS")
low, high = q(.79), q(.81)
assert q(.27)**2 < 1-q(1.02)*(high**2+R(1,4))
assert q(.38)**2 > 1-q(.98)*(low**2+R(1,4))
assert q(.6) < (1-q(.38))/q(1.02)
assert (1+q(.38))/q(.98) < q(1.42)
p, a = q(.75), q(1.24)
assert (1-q(.27))/q(.98) < p
assert (1+q(.27))/q(1.02) > a
assert q(.98)**3 > q(.96)**2
r = q(.6)
assert 1/r**2 < 3 and 2/r**3+q(.75)/r**4 < 16
assert 6/r**4+3/r**5 < 86
assert 1/r**3 + 1/r**2 < 8 and 2*(3/r**4+2/r**3) < 66
assert (86*8+3*16*2*8+3*66)/q(.96) < 2000
assert 3/q(.96)+2 < 6
dx = R(1,10**6)
assert low/p - 8*dx > q(1.04)
assert high/a + 8*dx < q(.67)
assert low/q(1.42) - 8*dx > q(.54)
assert 8*dx < q(.04)
assert wp(p)*q(.27)/p**2 - 2000*dx > q(.50)
assert wp(a)*q(.38)/a**2 + 2000*dx < q(.15)
print("Orbital rectangle and fixed angle windows: PASS")
assert (q(1.04)**2-q(.67)**2)/(2*R(22,7)) > q(.10)
assert q(.54)**2-q(.04)**2-q(.02)**2 > q(.2)
assert q(.50)-q(.15) > q(.2)
assert (q(.04)+q(.02))**2/(q(.54)-q(.02))**2 < q(.02)
assert low/q(1.42)-q(.02) > q(.5)
for n in range(2,2002,2):
    assert gcd(n+1,4*n)==1 and (4*n*n//2)%(4*n)==0
print("Initial contrast margins, speed exclusion and 1000 grid examples: PASS")
