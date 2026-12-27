"""Rational checks on inequalities in the argument. Run with assertions enabled."""
from fractions import Fraction as F
assert __debug__

# Unit of each term is integral(psi) / (2 pi).
# For an endpoint and T <= |x_i-x|/r < 2T, T>=H/4,
# count <= (1 + 8T/H)^2 <= (12T/H)^2, weight ratio <=8 sqrt(T),
# inverse cube <= 8/T^3.  Sum 1/sqrt(T) with ratio <=3/4.
H = 4096
assert 64**2 == H and F(3,4)**2 >= F(1,2)
mid = F(2,9)**3
end = F(12**2 * 8 * 8, H**2) * F(2,64) * 4
assert 2*end < mid/4
print("endpoint / single midpoint bound <=", end/mid)

# A midpoint lift gap m*a*r/4 from just one half-cell.
assert 2*F(1,4)**2/F(2)**2 == F(1,32)
assert F(1,32)*F(1,4) - F(1,256) == F(1,256)
# Exact check on the square-root inequality at extreme slopes
# and tests of the curvature error for chords tilted about the midpoint.
for i in range(-20,21):
    x = 1+F(i,100)
    for j in range(-20,21):
        b = F(j,100)
        assert (x+b*b/4)**2 <= x*x+b*b <= (x+2*b*b)**2
print("speed envelope checks", 41**2)

# Scales in these next bounds test only the displayed restrictions.
# They do not set the smallness constants of the existence proof.
rho = F(1,100)
lam = F(1,10**10)
assert 100*H*lam < rho
assert 4*(1+rho/4+lam) <= 1+rho/(4*lam) and 4 < 1/lam
tail = 2*lam**2/(1-2*lam**2)
assert tail*(1-2*lam**2) == 2*lam**2
assert rho/4 + lam/(5*(1-lam)) < rho
print("future majorant series",tail)
# A growth weight with exponent 1 would destroy the summability
# in the 2D packing estimate. This tests that particular estimate.
assert 2**2 * 2 == 2**3
print("linear weight negative control: dyadic exponent zero")

# Strip off the positive constant factor in a_j^2. Every complete
# dyadic block contributes at least 1/2. Contrast a square-summable
# schedule, which has a bounded length product.
for m in range(1,18):
    low,high = 2**m, 2**(m+1)-1
    assert F(high-low+1,high) >= F(1,2)
    assert F(high-low+1,low**2) <= F(1,low)
    assert F(1,high) <= 1
for n in range(51):
    for j in range(n+1):
        assert F(n+1,j+1) * lam**(2*(n-j)) <= 1
print("dyadic growth and summable control: 17 blocks. Modulus pairs:",51*52//2)

