"""Rational enclosures in mesh.md. Integer outward rounding and a positive log series."""
from fractions import Fraction as Q
from math import isqrt
if not __debug__:raise SystemExit("Enable assertions")
S=10**24
def up(x):return -((-x)//1)
def down(x):return x//1
class I:
    def __init__(self,a,b=None):
        b=a if b is None else b
        self.a=Q(down(Q(a)*S),S)
        self.b=Q(up(Q(b)*S),S)
        assert self.b>=self.a
    def __add__(self,z):
        z=i(z)
        return I(self.a+z.a,self.b+z.b)
    __radd__=__add__
    def __neg__(self):return I(-self.b,-self.a)
    def __sub__(self,z):return self+(-z)
    def __rsub__(self,z):return -self+z
    def __mul__(self,z):
        z=i(z)
        a=[u*v for u in (self.a,self.b) for v in (z.a,z.b)]
        return I(min(a),max(a))
    __rmul__=__mul__
    def __truediv__(self,z):
        z=i(z)
        assert z.a>0
        return self*I(1/z.b,1/z.a)
def i(x):return x if isinstance(x,I) else I(x)
def sqrt(x):
    x=i(x)
    return I(Q(isqrt(down(x.a*S*S)),S),Q(isqrt(down(x.b*S*S))+1,S))
def log(x):
    z=(x-1)/(x+1)
    assert 0<z.a<=z.b<1
    w=z
    t=I(0)
    for j in range(220):
        t+=w/(2*j+1)
        w=w*z*z
    return 2*t+I(0,2*w.b/(441*(1-z.b*z.b)))
d=sqrt(Q(3,2))-1
def U(x):return sqrt((x-d)*(x-d)-2*d*d)
def test(x):return U(x)-U(1)+2*d*log((x-d+U(x))/(1-d+U(1)))-x
l=Q('6.2324333093')
r=Q('6.2324333094')
assert test(i(l)).b<0<test(i(r)).a
s=I(1)/sqrt(2)
p=s*(1+d/I(l,r))
E=8*(s+p+sqrt(1-p*p))
scale=I(Q('1.58740105196819'),Q('1.58740105196821'))
assert scale.a**3<4<scale.b**3
v=E/(2*scale)
assert Q('5.3429869654')<v.a<v.b<Q('5.3429869656')
assert Q('0.00763648')<(12*sqrt(2)-E).a<(12*sqrt(2)-E).b<Q('0.00763650')
print("6.2324333093 < R/a < 6.2324333094")
print("0.00763648 < interface saving / R^2 < 0.00763650")
print("5.3429869654 < optimum normalized full area < 5.3429869656")
