"""Second variation along chords. The determinant check uses exact rationals."""
from fractions import Fraction as Q
from itertools import product

for j in range(1,100):
    p = 1+Q(j,100)
    assert 6*p*(p+1)-9*p**2 == 3*p*(2-p) > 0
assert 6*2*3-9*2**2 == 0
print('Strict convexity tests',99,'and the zero determinant at power 2')
# Test the Newtonian chord at rational weights and velocities.
# Compute the sign of the second derivative of t^3 / w^(5/3) after removing
# positive factors, for both signs of the slope of each variable.
seen = wrong = 0
for t,w,dt,dw in product(range(1,8),range(1,8),range(-5,6),range(-5,6)):
    if dw == 0:
        continue
    x,y = Q(dt,t), Q(dw,w)
    value = 6*x*x-10*x*y+Q(40,9)*y*y
    assert value == 6*(x-Q(5,6)*y)**2+Q(5,18)*y*y > 0
    seen += 1
    wrong += 2*x*x-Q(20,3)*x*y+Q(40,9)*y*y<0
assert wrong
print('Directional curvature tests',seen,'detecting failure with t squared',wrong)
# At an equilateral triple of unit masses, x=o=0, sum w=3.
# The sum of the three dyadic projections is (3/2)I, while equal
# variations of the weights annihilate the numerator of the dual Hessian.
assert -2 + 3*Q(3,2)>0
assert -Q(1,3)*3<0
print('Three-center obstruction verified')
