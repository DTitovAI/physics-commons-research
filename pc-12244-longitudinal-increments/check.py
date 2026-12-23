"""Python 3, standard library. Exact identities and analytic shear examples."""
from fractions import Fraction as F
from math import sqrt, cos, sin, pi, factorial

# Longitudinal reconstruction on the full Taylor family of local shears
# u=(0,x_1^k,0), centered at 0 with radius 1.
def sphere(k):
    return F(1, (k+1)*(k+3)) if k%2 == 0 else F(0)

def parabolic(k):
    return F(15, (k+1)*(k+3)*(k+5)) if k%2 == 0 else F(0)

for k in range(1, 81):
    residual = -90*sphere(k)/((5+k)*(6+k))
    strain = 45*sphere(k+1)/(5+k)
    assert residual == -parabolic(k)*6/(6+k)
    assert strain == k*parabolic(k-1)*3/(5+k)
print("80 shear monomials: exact residual and strain")

a0 = F(45**2,3)*F(4,45)/7
b = F(90**2,9)*(F(1,7)-F(2,8)+F(1,9))
assert (a0,b) == (F(60,7), F(25,7))
assert 2*a0/b == F(24,5) and 2/b == F(14,25)
print("A, B, g*rho^2, d^2/g threshold:", a0,b,2*a0/b,2/b)

for i in range(1,21):
    g=F(i,5)
    for j in range(100):
        x=F(j,7)
        assert (g+x)**2/(b*(g/2+x)) == (2*g+x*x/(g/2+x))/b
        assert g/b*(1+x/g)*(b*g+b*x) == (g+x)**2
        d=F(j,25)
        a=b*g/2
        opt=max(F(0),d*d*b/4-a/b)
        sup=d*sqrt(a) if b*d<=2*sqrt(a) else d*d*b/4+a/b
        assert abs(d*sqrt(a+b*opt)-opt-sup)<1.e-12
        assert d*sqrt(a+b*x)-x <= sup+1.e-12
print("2000 threshold, resolvent and optimization checks")

# Exact ball series for E[n2^2 cos(s*t*n1)], 3s^2 radial measure.
# Last omitted order 82 has uniform absolute remainder <= 8^82/82!.
def phi(t):
    return sum((-1)**(k//2)*3*sphere(k)*t**k/((3+k)*factorial(k))
               for k in range(0,82,2))
assert F(8**82,factorial(82)) < F(1,10**45)
# u=(0,sin x,0). w=(cos y-sin x sin y, -cos x cos y, 0).
# Average first in y. This gives energy 1 at every x, so D^2 is
# the constant coefficient of V. The mean of |grad w|^2 is 3/2.
for r in [F(1,4),F(1),F(2),F(4)]:
    c0=F(1,3)-phi(r)
    c2=phi(r)-(F(1,3)+phi(2*r))/2
    assert c0 >= abs(c2)
    # Check the weighted production inequality before scaling by tau.
    assert F(1,16) < c0*(a0/(r*r)+b*F(3,2))
    print("R = %4.2f : L_R^2 = %.8f %+.8f cos(2x)" %
          (float(r),float(c0),float(c2)))

# Independent elementary quadrature of the active production example.
p=e=g=0.
m=32
for i in range(m):
    for j in range(m):
        x,y=2*pi*i/m,2*pi*j/m
        w1=cos(y)-sin(x)*sin(y)
        w2=-cos(x)*cos(y)
        p-=w1*w2*cos(x)
        e+=w1*w1+w2*w2
        g+=2*(cos(x)*sin(y))**2+(sin(y)+sin(x)*cos(y))**2+(sin(x)*cos(y))**2
assert all(abs(t/m**2-u)<1.e-12 for t,u in [(p,.25),(e,1),(g,1.5)])
print("periodic production, energy, gradient power: 0.25, 1, 1.5")
print("PASS")
