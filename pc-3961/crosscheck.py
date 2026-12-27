"""Independent checks using the closed square, plus exact bookkeeping of powers."""
from fractions import Fraction as F
from math import sqrt,pi,exp,erf,hypot

assert __debug__
# Unit square starting at (0,0) oriented toward (1,0).
# At (z h,z h,0) the bottom and left combine with opposite distant sides.
def segment(z,L):
    return .5*(erf((L-z)/2)+erf(z/2))
def square(z,h):
    L=1/h
    return sqrt(2)*abs(exp(-z*z/4)-exp(-(L-z)**2/4))*segment(z,L)
q=sqrt(.5+1/pi)
for k in (3,5,7,10):
    h=2.0**(-k)
    samples=[square(i/1000,h) for i in range(-12000,12001) if hypot(i/1000,i/1000)*h<.25]
    assert max(samples)<q
    print("h",format(h,'.9g'),"sampled square peak",format(max(samples),'.9f'))
# Balance h R^(3/2) / sqrt(r) = R^(-1/2), R=h^(-1/2) r^(1/4).
for R,unit,goal in ((F(-1,2),1,F(1,4)),(F(1,4),F(-1,2),F(-1,8))):
    assert unit+F(3,2)*R == -R/2 == goal
# Kinematic lower bound after pairing opposite odd corrections.
for gap in (F(1,10), F(1,2000)):
    for z in (F(0),F(8),F(-1,2)):
        for u in (1-gap,-1+gap):
            for v in (1-gap,-1+gap):
                e1=1-gap/2+z-u
                e2=1-gap/2-z-v
                assert (e1*e1+e2*e2)/2 >= (gap/2)**2
assert 3-2*2 == -1
print("Weighted cutoff powers and opposite-angle controls passed")
