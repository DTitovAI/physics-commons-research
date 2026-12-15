"""Integer checks for finite.md. Requires only the Python standard library."""
from math import comb, factorial
if not __debug__:
    raise SystemExit("Enable assertions")
N, d, m = 4096, 1639, 2**20
# log(10) < 12/5 by truncating the positive exponential series.
assert sum(12**k * 5**(6-k) * (factorial(6)//factorial(k)) for k in range(7)) > 10*5**6*factorial(6)
assert 8*(m-1)*4**d < 5**d
assert 9**d * (19200*m**4*(N+1)*(25+12*N))**2 < 25*10**d
assert m*sum(comb(N,k) for k in range(d)) < 2**N
print("Packing and both bounds pass at N = 4096, d = 1639, m = 1048576.")
# GF(64) = binary polynomials modulo x^6+x+1. Test for every possible small factor.
def remainder(a,b):
    while a.bit_length()>=b.bit_length():
        a^=b<<(a.bit_length()-b.bit_length())
    return a
assert all(remainder(0b1000011,g) for g in range(2,16))
assert all(sum(bin(a&x).count("1")%2 for x in range(64))==32 for a in range(1,64))
m=4*64**4
d=(64-4)*32
assert 8*(m-1)*4**d < 5**d
assert 9**d * (19200*m**4*(N+1)*(25+12*N))**2 < 25*10**d
print("Explicit evaluation code: N = 4096, d >= 1920, m = 67108864. Both inequalities pass.")
assert 2**3 * 9**20 < 10**20
assert 2**3 * 4**160 < 5**160
assert 2**3 * 5**400 * 3**160 < 2**400 * 3**400 * 2**160
print("Asymptotic packing and both exponents pass at rate 3/400.")
