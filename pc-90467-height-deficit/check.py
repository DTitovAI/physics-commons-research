"""Exact rational scalar certificate. Run with Python 3 without -O."""
from fractions import Fraction as F
from math import factorial as fac
assert __debug__
R=lambda s:F(str(s))
pl=R(3.14159)
pu=R(3.14160)
a=F(31,10)
b=R(.0268)
bu=R(.0464)
c=R(.0051)
M=R(.0183)
u=F(6,5)
rho=F(67,50)
# Taylor bounds for nonnegative x <= 5. The first omitted terms decrease.
def sinlo(x):return sum((-1)**m*x**(2*m+1)/fac(2*m+1) for m in range(10))
def coshi(x):return sum((-1)**m*x**(2*m)/fac(2*m) for m in range(11))
def g(h):return sum(sinlo(j*h)/j for j in (a-1,a+1))/2
def lowB(h):
    return sum((-1)**m*j**(2*m+1)*h**(2*m+3)/((2*m+3)*fac(2*m+1))
               for j in (a-1,a+1) for m in range(10))/(4*a)
def weighted_g():
    return sum((-1)**m*j**(2*m)*u**(2*m+2)/(fac(2*m+1)*(2*m+2)*(2*m+3))
               for j in (a-1,a+1) for m in range(10))/2
L=pu/2
assert L*(a-3)/(a*a-1)<M
assert 1/(1-(L/10)**2/6)<R(1.005)
assert F(4,3)+R(.005)/(3*(1-R(1.005)/2)) < rho
assert (pl/2)*(1-(L/10)**2/2)/(2*a*(a*a-1))-(L/10)/(a*a-1)**2 > b
assert pu/96+R(1.733)/128<bu and R(1.733)**2>3
x=F(22,5)
assert sinlo(x)-x*coshi(x)>0
assert pu/(96*36)+3*L/(16*72)+L*(L-x/3)**2/432 < c
assert lowB(R(.7))>b
assert g(u)>0 and min(g(R(.3)),g(R(.7)))>R(.25)
assert lowB(R(.3))>b-F(1,40)
def mass(h):return h-h*h/(2*u)
upper=sum((mass(F(i+1,100))-mass(F(i,100)))*max(0,b-lowB(F(i,100))) for i in range(70))
assert weighted_g()>R(.122) and upper<R(.011)
margin=((4-rho)**2*b-rho**2*bu)/8-(4-rho)*M/10-2*c*M/(b-M/10)
assert margin>F(9,10000)
print('Rational bounds passed. Decimals for display only.')
print('weighted G lower %.8f, deficit upper %.8f'%(weighted_g(),upper))
print('strict margin',margin,'> 9/10000')
