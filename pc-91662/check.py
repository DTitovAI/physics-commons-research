"""Rational checks for the separation lemma, gap foliations and finite-p tests."""
from fractions import Fraction as F

# Machin's identity. Consecutive partial sums enclose each arctangent.
def atan_bounds(n):
    t = F(0)
    for i in range(14):
        t += F((-1)**i,(2*i+1)*n**(2*i+1))
    return t, t+F(1,29*n**29)

lo,hi = atan_bounds(5)
ll,hh = atan_bounds(239)
pi0,pi1 = F(314159,100000),F(314160,100000)
assert pi0 < 16*lo-4*hh < 16*hi-4*ll < pi1
half = F(1,2)
t0,t1 = F(270,1000),F(271,1000)
assert t0+pi1*t0**2 < half < t1+pi0*t1**2
a0 = half-t1
assert a0+pi0/4 > 1
assert (F(36,100))**2 > F(32,225)*t1
assert a0 > F(478,1000)**2 and pi0 > F(177,100)**2
assert (F(478,1000)+F(177,100)*t0/2)**2 > half
# Without the area term in (1), the linear bound would be insufficient.
assert pi1/4 < 1
print("Square expansion: strict cap, transient and two-side bounds pass")

hmax = F(572,100)
assert 1+2*pi1 < F(27,10)**2
assert 4*pi0/hmax**2 > F(38,100)
assert 4*pi0*F(76,100)>3**2 and 4*pi0*F(38,100)>2**2
assert 5 > hmax*F(62,100) and 4*pi0 > F(24,100)*7**2
print("Component selection and no-nesting constants pass")

# Normalize r=1 and put y=2v^2/(1+v^2), s=z^2.
# Then y/(2-y)=v^2, x at s=v^2 must equal 1-sqrt(2y-y^2).
cases = 0
for i in range(1,100):
    v=F(i,100)
    y=2*v*v/(1+v*v)
    assert v*v==y/(2-y)
    assert (2*v/(1+v*v))**2==2*y-y*y
    assert (2*v-2*v/(1+v*v))**2==2*v*v*y-y*y
    for j in range(i+1,101):
        z=F(j,100)
        s=z*z
        # negative x derivative: y/sqrt(2sy-y^2) < 1/sqrt(s)
        assert s*y*y < 2*s*y-y*y
        assert (2*z)**2+(1-s)**2==(1+s)**2
        cases+=1
print("Middle gap: exact tangent and slice diagnostics =",cases)

p=F(201,200)
B=F(57,10)/(1-F(57,10240))
assert p**201 * B**200 * 1024 < F(5912,1000)**201
assert F(5912,1000)*F(1001,1000)<F(592,100)
assert F(1414,1000)**2 < 2 < F(1415,1000)**2
assert F(2506,1000)**2 < 2*pi0
assert (F(2000,3415)**15)*F(30,16*17) > F(503,1000)**15
print("Quantitative crossing bounds at p=201/200 and p=15 pass")
# For c=(p-2)/(p-1), the derivative sign for the angle law
# is given by (2-c)k-c, positive for k>=1.
cases = 0
for i in range(1,101):
    p=1+F(i,10)
    c=(p-2)/(p-1)
    def ratio(k):
        return (k-1)**2/(k*(k-c))
    for j in range(1,101):
        k=1+F(j,10)
        assert (2-c)*k>c and ratio(k)<ratio(k+F(1,10))<1
        cases+=1
print("Sector exponent monotonicity diagnostics =",cases)
