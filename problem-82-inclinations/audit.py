"""Independent exact checks of constants, algebra and the restricted obstruction."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
if not __debug__: raise RuntimeError("run with assertions")
for d,k,m,r,x,row in [
(F(17,33),F(57,100),F(9,10),F(774,1000),F(1,3),
 (F(532223,237600000),-F(723077,316800000),F(538877,600000),F(13906093,660000000))),
(F(1,2),F(53,100),F(7,8),F(81,100),F(3,10),
 (F(2917399,3744000000),F(2526233,811200000),F(1257233,1440000),F(877661,48000000)))]:
    assert m*4/7<=d and k**3/(6*(1-k*k))<F(46,1000) and k>F(1,2) and 3*k*k<1
    def h(c): return ((1-d*k*c)+d-1-m*(k-1+(r+(1-c*c)*(1-k*k)/r)/2)-(1-m)*(1-2*c*c/3))*(1+c)-m*(1-c)*((2+c)*k-1)**2/4
    # h is a cubic, evaluate derivative by exact four-point stencil
    dh=(h(x-2)-8*h(x-1)+8*h(x+1)-h(x+2))/12
    g=h(x)/(1+x)
    dg=(dh-g)/(1+x)
    lg=m*((1-k*k)/r + k*k/2-(1-k)**2)+4*(1-m)/3
    corner=d*(1-k*k)-m*(k*(1-k)+k**3/6)-(1-m)*(1-2*k*k/3)
    assert (g,dg,lg,corner)==row
    assert g>F(7,10000) and abs(dg)<F(1,250) and lg>F(4,5) and corner>0
    print("eta",1/(1+d),"rational lower margin",g-dg*dg/(2*lg))
# Verify the rational identity after clearing denominators on an interpolation grid.
# The difference is polynomial in c,t after multiplying by (1+ct)^2 (1-t^2).
# Its degrees are at most (4,6).
for c,t in product(map(lambda i:F(i,5),range(5)),map(lambda j:F(j,7),range(7))):
    v=(1-c*t-2*t*t)/(1+c*t)
    R=2*(c+t)/(1+c*t)-c
    assert R-v*c>=0
    assert (R-v*c)**2==(1-v)**2+(1+v)**2*(1-c*c)*t*t/(1-t*t)
# At the polar boundary of the first provisional test the flow is insufficient.
c=F(3,10); t=F(3,5); z=(c+t)/(1+c*t)
h=(z-c)/2; L=F(11,7)
assert h*h==(1-c*c)*(1-z*z)*t*t/(4*(1-t*t))
assert h-(1-z)/2==F(133,1180)
print("unfunded transfer at R=1",h-(1-z)/2)
c=F(3,5); d=F(17,33); limit=2*d*(1-c)
# sqrt(41)/5 - 1 > 7/25
assert F(41,25)>(1+F(7,25))**2
assert min(F(7,25)+(L-1)*(1-c),1-c*c)>limit
print("twice available rare singles",limit,"strictly below both component costs")
