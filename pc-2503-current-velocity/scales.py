"""Exact cross-checks for the quantitative appendix."""
from fractions import Fraction as F
assert __debug__

# Use classical 3 < pi < 22/7. Bound sinh(1/2) by the first term and
# a geometric upper bound using the ratio between successive odd terms.
assert F(22,7)**2 < 10
assert F(1,2)/(1-F(1,24)) < F(3,5)
assert F(5,6)/(1+F(1,100)) > F(3,4)
assert 1-20*(F(1,100)+F(1,400)) == F(3,4)
assert 3*3 > 8
assert F(3*3,4)/(1+20) > F(1,10)
print("Cutoff-line constants passed, including the factor 1/10.")

count=0
for gamma in [F(1),F(2,3),F(1,100),F(1,10**6)]:
    for a in [F(1),F(7,5),F(1,8)]:
        m=1/a
        for link in (gamma*a,a):
            m=1/(link**2*m)
        assert m==gamma**2/a
        x=mass=F(0)
        w=F(1)
        for n in range(1,201):
            x += 1/(a*a*w)
            w *= (a/(a*gamma if n==1 else a))**2
            mass += w
            assert x/mass-m*m == gamma**2*(1-gamma**2)/(a*a*n)
            count += 1
print("Exact weak-link prefix identities:",count)
