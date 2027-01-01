"""Checks independent of the symbol construction. Standard library."""
from fractions import Fraction as R
from itertools import product
# On Euclidean four-space compare a single image Gaussian under a left
# quaternionic rotation (choose the orientation for trivial action on Lambda+).
# Its displacement squared is 2*(1-c)*|x|^2 and cotangent trace is 4c.
# This tests the identity for a nonconstant diagonal. No freeness is needed.
def time_and_space(c,t,x):
    y=sum(v*v for v in x)
    # time derivative of the scalar kernel divided by that kernel
    time=-2/t+(1-c)*y/(2*t*t)
    a=(1-c)/(2*t)
    space=sum(4*a*a*v*v-2*a for v in x)
    return (4-4*c)*time,2*space
count=0
for c,t in product([R(0),R(1),R(-1),R(-3,5),R(5,13)],[R(1,11),R(1),R(37,3)]):
    for v in product([0,1,2],repeat=4):
        left,right=time_and_space(c,t,v)
        assert left==right
        count+=1
print(count,'rotation image terms OK')
# Integral normalization on a compact Ricci-flat K3 via Gauss-Bonnet,
# using full ordered Riemann components. Compare b0+b+ - b1.
assert R(32*24,16*12)==1+3-0
print('K3 normalization OK')
# Thin product cylinder model. w(s) has powers 4 then 3. The time-integral
# estimate uses 2/a*(1/a-1/R). Check the two regimes at many intermediate scales.
for j in range(1,35):
    a=R(1,2**j)
    for k in range(36):
        r=R(1,2**k)
        assert min(r,a)*r**3==min(r**4,a*r**3)
    assert 2/a*(1/a-1)<=2/a**2
print('collapsed model scalings OK')
