"""Rational bounds for the decimal comparisons in the proof."""
from fractions import Fraction as F
def q(n): return F(str(n))
def exp_upper(x):
    assert 0<=x<33
    s=t=F(1)
    for i in range(1,33):
        t=t*x/i
        s+=t
    return s+t*x/(33-x)
def below_exp(x,y): # y < exp(x)
    s=t=F(1)
    for i in range(1,9):
        t=t*x/i
        s+=t
    return y<s
r=q(1.02); a=q(.002); c=q(1.2); N=10**9
assert q(.595)**4*8>1 and q(.354)**2*8>1
assert 2*q(.595)+q(.354)<q(1.55)
assert F(8,19683)>F(1,2500)
assert F(2500,N)<q(.35)**12
for bound,spread,nxt in [(q(.35),6,q(.008)),(q(.008),q(.07),q(.0011)),(q(.0011),q(.009),q(.00101))]:
    assert q(7.5)*bound < spread*(1-q(1.5)*bound)
    assert exp_upper(F(spread))<N*nxt**3
assert exp_upper(q(.009))<r and below_exp(q(.02),r)
assert N*q(.00101)**3>r
assert exp_upper(3*q(.00101)*(q(2.5)+q(.01)))<r
print('PASS  mass bootstrap and cone invariance')
assert q(1.07)**6*r**4<2 and q(1.41)**2+9*a*a<2
assert (1+1/(1+r))*q(1.41)*q(1.07)>q(2.2)
assert a/q(2.2)<q(.001)
v=q(3.78)
assert v+1/v>2+2*r and v*v<3*(1+v)
assert 3*r*2*r/(1+2*r)*q(1.001)<q(2.1)
assert q(6.2)*(2+9*r*r/2)<42
assert (q(1.01)*q(1.41))**2>2
print('PASS  gap and velocity constants')
assert q(1.5)**2==1+q(1.5)/c
assert (c*c*r/2+85*c**4*r**3/8+q(1.01)*43*c)/q(2.2)<35
assert (F(3,4)/(2*c))**4*2<q(.52)**6
C=35+(q(1.01)+q(2.01)*q(1.5)**2)*43*q(.52)
assert C<161 and 3*322*q(.00101)<1
print('PASS  derivative coefficient <=',C,'< 161 and cubic contraction at n >=',N)
assert 9+2*q(1.415)*9/q(1.41)<28 and q(1.415)**2>2
assert q(1.41)-9*a**2/q(1.41)>1
assert 4+a+28<34
print('PASS  last-gap tilt lower bound ingredients')
