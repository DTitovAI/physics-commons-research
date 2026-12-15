"""Rational checks for the estimates in proof.md and rotation.md. No external libraries."""
from fractions import Fraction as F
from math import factorial
if not __debug__: raise SystemExit('Enable assertions')

def atan_consecutive(q,n):
    a=sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n))
    b=a+F((-1)**n,(2*n+1)*q**(2*n+1))
    return min(a,b),max(a,b)

al,ah=atan_consecutive(5,21)
bl,bh=atan_consecutive(239,6)
pi=F('3.1415926535')
assert pi<16*al-4*bh<16*ah-4*bl<pi+F('0.0000000001')
low=F('1.58740')
assert low**3<4
K4=1024/(2187*pi**2*(1+low/6)**3)
assert K4<F('.02346')<F('.154')**2
# J = sqrt(V) C sqrt(s), J^4 = V^2 C^6 2^(2/3).
assert F('1.58741')**3>4
assert 256*F('1.58741')/(243*pi**2)<F('.642')**4
print('K^4 < 0.02346, K^2 < 0.154 and J < 0.642.')

def check_sign(order,x,derivative,sign):
    x=F(x)
    # Taylor polynomials of degree 47 with a common Lagrange remainder bound.
    si=sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(24))
    co=sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(24))
    err=x**48/factorial(48)
    # psi_0=sin x, psi_1=sin x/x-cos x; propagate coefficients of sin and cos.
    a,b=(F(1),F(0)),(1/x,F(-1))
    for j in range(1,order):
        a,b=b,tuple((2*j+1)*y/x-z for y,z in zip(b,a))
    if derivative:
        b=tuple(z-order*y/x for z,y in zip(a,b))
    assert sign*(si*b[0]+co*b[1])>err*(abs(b[0])+abs(b[1]))

for data in [(1,'4.49',0,1),(2,'5.75',0,1),
             (1,'2.7437',1,1),(1,'2.744',1,-1),(1,'6',1,-1),
             (2,'3.87',1,1),(2,'3.88',1,-1),(3,'4.90',1,1)]:
    check_sign(*data)
assert F('4.49')**2>20 and F('5.75')**2>33
assert F('2.7437')**2>F('7.52') and 4/(F('2.744')**2-2)>F('.72')
assert F('3.87')**2>F('14.97') and 6/(F('3.88')**2-6)>F('.66')
assert F('4.90')**2>24
print('Eight Bessel sign tests and the spectral and projection brackets pass.')

def penalty(k2,weight,m2,p):
    return k2+weight*m2/(1+weight*(1-m2)/(36-p))
assert penalty(F('7.52'),F('4.5'),F('.72'),F('10.60'))>F('10.60')
assert penalty(F('14.97'),9,F('.66'),F('19.95'))>F('19.95')
assert K4*F('4.61')**4<F('10.60')
print('Trace comparison certifies thresholds 10.60 and 19.95. Energy decay for R <= 4.61.')

R=F('5.3')
p=F('18.52')
J=F('.642')
assert K4*R**4<p
assert 3*J**2*R**2>4*F('4.31') and F('4.31')**2>p
assert J**2*R**2*p*F('4.31')-p**2<25**2
g=1/(36**2*(36-p))
Q=4/(F('14.97')*F('5.75')**2*(F('19.95')-p))
for order,t in [(1,20),(2,33),(3,24)]:
    assert order**2/(t**2*(t-p))<Q
# For orders >= 4 use k^2 >= l(l+1)+8.97 and l^2 <= k^2.
assert 1/(F('28.97')*(F('28.97')-p))<Q
D2=F('.28')*(1+F(25,36)**2)/(36-p)
assert 0<g<Q
bound=(p-F('7.52'))*(D2/(1-g/Q)+R**2*Q/4)
assert bound<F('.700')<F('.72')
print('Rotation test at R = 5.30. Necessary squared dipole coefficient < 0.700.')
print('Exact upper endpoint:',bound)
print('Squared dipole coefficient > 0.720. Contradiction.')
