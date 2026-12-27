"""Independent exact checks of the two transport regimes and a flat primitive."""
from fractions import Fraction as F
assert __debug__
count = 0
for k in range(4,19):
    x = F(1,2**k)
    for y in {F(j,8)*x for j in range(-8,9)} | {-F(1,8), F(1,8)}:
        for z in (-1,0,1):
            # B = z*(1+y), clock frozen at any of these cosines
            dx = x**3*(y+x**4*z)
            dy = x**3*(x-4*x**3*z*(1+y))
            v = y/x
            dv = (x*dy-y*dx)/x**2
            if abs(v) <= F(1,4):
                assert dv >= x**3/2 and abs(dx/x) <= dv
            if v <= -F(1,4):
                assert -dx >= x**3*abs(y)/2
            if v >= F(1,4):
                assert dx >= x**3*abs(y)/2
            assert dy > 0
            count += 1
# On y=-x in the quadratic problem, x(t)^(-3)=x0^(-3)+3t.
# For L=x^(-3) and exp(-L)*sin(phi), the derivative has coefficients
# (-3,nu) in the basis (sin,cos). Integrate both terms by the resolvent.
for nu in [-13,-3,1,11]:
    sin_coeff = F(-3*3 + nu*(-nu),9+nu**2)
    cos_coeff = F(-3*nu + nu*3,9+nu**2)
    assert sin_coeff == -1 and cos_coeff == 0
# If B is replaced by a total-degree perturbation x*y^3, monotonicity can fail.
x,y = F(1,4096),F(1,8)
assert x-y**3 < 0
print("Exact transport samples",count,"primitive tests",4)
print("Dropping transverse divisibility detected by a sign reversal.")
