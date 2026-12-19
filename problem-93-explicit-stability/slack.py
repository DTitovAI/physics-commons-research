"""Scalar inequalities used in the proof. Standard library, rational arithmetic."""
from fractions import Fraction as R
if not __debug__: raise RuntimeError("Enable assertions")
p0,p1=R('0.27216'),R('0.27217')
assert p0**2<R(2,27)<p1**2
a=R('4.9')
assert a*a>24
e=R(1,50)
q0=R('2.4')
m0=R('0.45')
F=R('0.57')
assert q0+a*(e+e**2/8)<R('2.5')
assert m0+F*a*(e+e**2/8)<R('0.51')
d=7*e/3
q,m=R('3.78'),R('1.24')
assert q0+6*a*d<q and m0+F*6*a*d<m
j,b=R('3.76'),R('0.53')
assert R('3.4')+2*q*d<j and R('1.5')*p1+2*m*d<b
for h in (0,1):
    for A,B,C in ((j,q,11),(b,m,R('2.5'))):
        assert (4*A*(1+h)+2*B*(1-h)*(2-h))/3<C
K=22**2*R(27,2)
for g,L,w in ((R('0.51'),R('2.5'),47),(R('2.5'),11,226),(F,1,48)):
    assert L<=5*g and K*g*g+81*L**2<w*w
assert K+18**2<83**2
assert K+81*25>(29+9*7)**2
for k in (29,83):
    assert p0-226*e/k>R('0.11')
    assert (1-47*e)/k>R(1,1400)
    assert R(48,k)<R('1.7')
    f=R('0.015')
    assert p0-226*f/k>R('0.15')
    assert (1-47*f)/k>R('0.0035')
D=R('0.01')
assert (1+1/(1-D))*D**2<(f-D**2/2)**2
assert R('0.15')>p1*(4+8*f/3)/8
assert R('0.0035')*(1-D)>p1*f/4
c=R(1221,1229)
assert 2*(1-c*c)>R('0.16')**2
assert 3*(1-c)/(2-c)==R(24,1237)<e
print('All rational constant, endpoint and radius tests passed.')
