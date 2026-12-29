"""Rational bounds for Theorem 2 and the test. Use Python without -O."""
from fractions import Fraction as F
import sys
if not __debug__: raise RuntimeError("Assertions required")
def d(s):return F(str(s))
t0,t1=d(1.2807764),d(1.2807765)
assert (4*t0-1)**2<17<(4*t1-1)**2
mu=d('0.000001')
T0,T1=t0+2*mu,t1+2*mu
assert d(1.28)<t0<T1<d(1.281)
assert 1-t1/(t1+2*mu)>mu
# Theorem 1 filters a moving eigendirection when delta <= 0.008
w=d(0.008)
D=d(0.0103)
assert d(1.281)*w+mu<=D and 5+4*(1+t1)**2<d(5.1)**2
a=d(0.022)
assert 3*D**2 < (a*(d(0.84)-2*D))**2
assert (1+a)**2*4*D+(2*a+a*a)*d(5.1)<d(0.294)
# Larger delta. Rational bounds for roots are squared before use.
for v,w,z,b,g in [(0.008,0.05,0.00182,0.347,0.174),(0.05,0.18,0.0114,0.402,0.170)]:
 v,w,z,b,g=map(d,(v,w,z,b,g))
 A=d(1.28)*d(0.245)*v*v/6
 J=d(1.281)*(d(0.091)+d(1.075)*w*w)
 assert mu<A and z*z<A and J<b*b
 assert F(7,16)*(d(1.281)*w*w/3+mu)+(b+mu/z)**2/(1-mu/A)<g
 assert d(1.281)*w+mu<d(0.35)*(d(0.84)-g)
print("Both moving-row intervals and singular perturbations verified")
# Two-row margin
r=d(0.02)
assert (1-r*r)*(1-r)/4>d(0.24)
assert 2/t0+F(1,2)+(T1/2)/(1-T1*T1/4)<4
assert (t0/2)*t0*t0/(1+t1)*d(0.48)>d(0.2)
assert 8*mu < min(r*r/40,d(0.2)*d(0.01)**2)
# Polar factor
assert (1-d(0.0103))**2<(1-r*r)*(1-r)
assert d(0.99979)**2<1-r*r and d(0.98994)**2<1-r
assert 2+d(0.51)*r-d(0.99979)*(1+d(0.98994))<d(0.021)
assert d(0.18)**2-d(0.021)>(d(0.096)+d(0.01))**2
assert d(0.096)**2>2*(d(0.046)+d(0.021))**2
assert d(0.046)**2>d(0.002)
assert d(0.01)**2*2<(1-2*d(0.49))**2
l0,l1=d(0.49)*T0,d(0.49)*T1
x0,x1=1-T1/2+d(0.0005),1-T0/2+d(0.0005)
assert (1-T1/2)*(T0/2+l0)*d(0.002)/(1+l1)>d(0.0005)
assert 1/(1+l0)<(1-r*r)*(1-r)/((1+T1)*x1)
assert T1*T1/(2*(1+T0)*x0)<d(0.999)
assert d(0.51)*T1/(1+l0)-F(1,2)+x1/(2*(1+l0))<d(0.013)
assert d(0.999)*(1+d(0.013)*r)<1
print("Polynomial margin, Schmidt defect, angular gain and two-row budget verified")
eps=F(1,10**13)
assert mu*mu>eps and t1*t1*2*eps/(F(1,2)-mu)<mu*mu
print("Schmidt-rank-two band at 1/2 minus",eps)
# Need the angular test: a balanced mismatched Bell line still gives D(t,t/2)=1.
# The polynomial identity is 2(1+t)(1-t/2) = t^2.
assert 2*(1+T1)*(1-T1/2)<T1*T1
print("Negative control: unrotated balanced allocation exceeds one at T")
