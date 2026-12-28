"""Exact checks of the coarse constants, plus a moving-coordinate numerical check."""
from fractions import Fraction as F
import cmath
from math import fsum

assert F(5)**2/6>4
assert 2+39*3==119
assert F(1,10000)**2 < F(1,400)**3
assert 2*F(1,10000)+39*3*F(1,400)<1
assert 1+(4+72)*F(4,3)<110
assert F(111,20000)<F(1,122)
assert 16+2*256+36 < 1000
assert 2+12*3*4 < 200
assert (1000+200)*20001*2 < 10**11
# The exponential series gives exp(1)<11/4 by bounding the tail after 1/4!.
assert 1+1+F(1,2)+F(1,6)+F(1,24)+F(1,120)*F(6,5)<F(11,4)
assert F(11,4)**(500+55)<10**250
assert 2**166>6*100*(221+3*500)*2
assert 2**166>100*10**11*501
print("Edge, strain, vertical integral and contraction constants: passed")

# Independent three-pole example. For d = (s, 1-2s, s) the outer pole is
# B=sqrt(1-3s/2), and the positive zeros squared solve a quadratic.
from math import sqrt,log
def lengths(s):
    B2 = 1-1.5*s
    A = 1+B2
    Q = sqrt(A*A-4*(1-2*s)*B2)
    ya,yb = (A-Q)/2,(A+Q)/2
    alpha = (B2-ya)/(yb-ya)
    return [0.5*(alpha*log(abs(x-ya))+(1-alpha)*log(abs(x-yb))) for x in [0.,B2]]
def derivative(s,outer):
    B = sqrt(1-1.5*s)
    U = -.75/B
    x = B if outer else 0.
    u = U if outer else 0.
    def f(t):
        y = t/(1-t)
        z = x+1j*y
        S = cmath.sqrt(z*z-2)
        V,dV = z,u
        for b,v,d,r in [(-B,-U,s,1.),(0.,0.,1-2*s,-2.),(B,U,s,1.)]:
            V -= d/(z-b)
            dV += -r/(z-b)+d*(u-v)/(z-b)**2
        return (-dV/V**2+z*u/S**3).imag/(1-t)**2
    N = 8000
    return fsum(f((i+.5)/N) for i in range(N))/N
cases = 0
for s in [.08,.15,.31,.36,.43]:
    t = 1e-5
    for k in (0,1):
        numerical = (lengths(s+t)[k]-lengths(s-t)[k])/(2*t)
        assert abs(derivative(s,k)-numerical)<2e-6
        cases += 1
print("Moving vertical integral versus explicit three-pole lengths:",cases)
