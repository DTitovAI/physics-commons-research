"""Rational checks of the finite example and a certified leading coefficient."""
from fractions import Fraction as F
from math import isqrt, comb

M = 1000
g = F(3, 10000)
assert g**3 * M**4 == 27
delta = F(1, M**4)
# p=1. q >= 1/2. Y is either q or 1/q.
D = 9*M**2/(10+g)
assert D <= M**2 and D + F(1,4) >= (F(9,10)*M)**2
k0 = F(9,10)*M
assert 1+2*k0 > 3  # exp(2k)>3, hence coth(k)<2
assert 4/k0 <= F(9,2*M)
assert 8/k0**2*(1+2/k0)**2 <= F(4,M)**2
assert D**2*F(4,M)**2*delta/(2*F(1,2)**2) <= F(6,M)**2
# sqrt(T) <= sqrt(T_f) + K
assert F(671,10000)**2 >= F(9,2*M)
T = (F(671,10000)+F(6,M))**2
assert T < F(55,10000)
# pi < 22/7, so the kernel on [1,2] is > 7/55.
upper = 2*F(55,10000)*F(55,7)
assert upper < F(87,1000)
print('Mean absorptance upper bound (strict)',upper)
# At omega in [1,2], 5 <= 9-omega^2 <= 8.
# Use Re eps = 1+9 M^2 / (D_omega + (g omega)^2/D_omega).
assert 1+9*M**2/(8+4*g*g/5) >= (F(9,10)*M)**2
assert 1+F(9*M**2,5) <= 4*M**2
assert 9*M**2*g/(64+4*g*g)>40
assert F(40,4*M) == F(1,100)
X = 4*(F(9,10)*M)**2 * F(2,100)*(1-delta)
assert 1+X>1000 # exp(X) > 1+X
print('Multiresonant proxy lower bound (strict) 999/1000')
# C = 2 (3/4 + 2 ln 2) integral_1^2 sqrt(1-w^2/9) dw.
# For sqrt(1-x), all terms after 1 are negative with magnitude ratio < x.
# For ln 2, use twice the arctanh series at 1/3.
nterms = 72
lo_log = 2*sum(F(1,(2*j+1)*3**(2*j+1)) for j in range(nterms))
hi_log = lo_log + F(2,(2*nterms+1)*3**(2*nterms+1))*F(9,8)
def term(j):
    return F(comb(2*j,j), 4**j*(2*j-1))*F(2**(2*j+1)-1, (2*j+1)*9**j)
hi_int = 1-sum(term(j) for j in range(1,nterms))
lo_int = hi_int - term(nterms)*F(9,5)
lo = 2*(F(3,4)+2*lo_log)*lo_int
hi = 2*(F(3,4)+2*hi_log)*hi_int
scale=10**12
assert lo*scale>3669246179815 and hi*scale<3669246179816
print('3.669246179815 < limiting M times optimum < 3.669246179816')
print('Rational example checks passed. The Maxwell estimates are analytic.')
