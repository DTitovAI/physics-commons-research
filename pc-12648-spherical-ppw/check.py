"""Exact certificate of slack for the example on S^3. No eigenvalue fitting."""
from fractions import Fraction as Q
if not __debug__:
    raise SystemExit("Use ordinary Python without -O")

def bounds(r):
    # 3 < pi < 4. Volumes use density (2/pi)*sin(theta)^2.
    assert 0<r and 4*r<Q(3,2)
    volume = Q(2,3)*(2*r)**3/3
    energy = Q(2,3)*((2*r)**3-r**3)/(3*r**2)
    assert 1-8*volume>0
    a_max = 8*energy/(1-8*volume)
    rho_max = 2*a_max
    assert 2*rho_max<3
    transverse_mass = Q(1,4)-Q(2,3)*(2*rho_max)**3/3
    # Numerator divided by rho^3, with |x| <= theta.
    numerator = Q(2,3)*(2**5-1)/5
    assert transverse_mass>0
    excess_ratio = numerator/transverse_mass * 8*a_max**2
    return a_max,transverse_mass,excess_ratio

r=Q(1,1000)
a,den,q=bounds(r)
assert a<13*r<1 and den>Q(1,5)
assert Q(2,3)*(2**5-1)/5 <5
assert q<200*(13*r)**2<Q(1,7)
print("8 holes at radius 1/1000. First eigenvalue below",a,"< 13/1000")
print("Cap trial mass exceeds 1/5. (cap second eigenvalue minus 3)/a is bounded by",q,"< 1/7")
# An intentionally coarser choice must fail this sufficient test.
assert bounds(Q(1,100))[2]>Q(1,7)
print("Control at radius 1/100: this certificate is inconclusive")
# Check signed orbit averaging and the linear eigenmode normalization
# in dimension 3 by all 2^4*4! signed permutations.
from itertools import product, permutations
x=(1,2,-2,4)   # divide by 5
b=(3,-1,7,2)
def dot(u,v):
    return sum(a*b for a,b in zip(u,v))
def vals():
    for perm in permutations(x):
        for signs in product((-1,1),repeat=4):
            yield dot(b,[s*t for s,t in zip(signs,perm)])
d=list(vals())
assert len(d)==384 and dot(x,x)==25
L=Q(dot(b,b),4)
assert Q(dot(d,d),len(d)*25)==L
assert dot(b,b)-L==3*L
assert Q(dot(b,x)**2,25)!=L
print("384 signed permutations: linear square and gradient averages agree exactly")
