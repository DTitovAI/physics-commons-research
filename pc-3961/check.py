"""Half-ray check including independent quadrature and worst radial direction."""
from math import sin, cos, exp, sqrt, pi, erf, radians

assert __debug__
def radial(s,c,r):
    return s*exp(-(s*r)**2/4)*(1+erf(c*r/2))

def simpson(f,b,n=1800):
    h=b/n
    return h/3*(f(0)+f(b)+sum((4 if j%2 else 2)*f(j*h) for j in range(1,n)))

# The value is maximal in the positive bisector direction on each circle.
# This follows directly in the ray integral by increasing its projection.
for alpha in (1,10,30,60,90,120,150,175,179.99):
    s,c=sin(radians(alpha)/2),cos(radians(alpha)/2)
    q=sqrt(s*s+2*c*c/pi)
    assert q<1
    peak=max(radial(s,c,i/1000) for i in range(20001))
    assert peak<=q+5e-15
    for r in (0,.125,.7,1.5,3,6):
        for sign in (-1,1):
            value=simpson(lambda l: exp(-((l-sign*c*r)**2+(s*r)**2)/4),r+16)
            assert abs(s*value/sqrt(pi)-radial(s,sign*c,r))<1e-10
    print(f"opening {alpha:6} deg   sampled {peak:.10f}   bound {q:.10f}")
assert radial(1,0,0)==1
print("Straight-line control has no strict deficit")
