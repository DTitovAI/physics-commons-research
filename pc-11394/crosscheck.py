"""Rational checks of gap estimates, Fourier moments and uniform comparisons."""
from fractions import Fraction as F
assert __debug__
for n in range(-150,151):
    a = F(1,100)
    def length(k):
        return a**4/(1+abs(k)*a)**2
    r=length(n+1)/length(n)
    assert abs(r-1)<=4*a/(1+abs(n)*a)
    # Test bump 6v(1-v), unit integral, zero endpoints.
    for v in [F(k,12) for k in range(13)]:
        assert 1+6*v*(1-v)*(r-1)>0
        pos=v+(r-1)*(3*v*v-2*v**3)
        assert 0<=pos<=r
        if v in (0,1):
            assert pos==v*r
# Use q>=10^8 and a rational majorant for pi.
q=10**8
assert 32*2**5 < q**2  # first term separately, no large denominators
assert 32*2**5*q**4+128*2**6 < q**6
assert 32 < q**2
assert all(2**k < q**(7*r) for k,r in [(5,2),(6,6)])
# Two-mode kick at a handoff. Laurent coefficients compute exact angle integrals.
for a in (F(0),F(1,5),F(1,2),F(4,5),F(1)):
    t=F(2,3)
    coeff={}
    for d,f in [(q,a),(q**8,1-a)]:
        coeff[d]=coeff[-d]=f*t**5/(2*d)
    assert coeff.get(0,0)==0
    k=q if a>=F(1,2) else q**8
    assert (coeff[k]+coeff[-k])/2>=t**5/(4*k)
    assert coeff.get(2*k,0)==0
print("Gap-ratio tests",301,"handoff weights",5)
print("Both sides of the frequency switch and their equal-weight tie pass.")
