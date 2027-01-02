"""Outward integer enclosures for the double-cut saddle and 3x3 test. Python 3.9+."""
from math import isqrt

S = 10**45
class I:
    def __init__(self, a, b=None):
        if isinstance(a, I):
            self.l, self.u = a.l, a.u
        elif b is None:
            assert isinstance(a, int)
            self.l = self.u = S*a
        else:
            self.l, self.u = a, b
            assert a <= b
    def __add__(x,y):
        y=I(y)
        return I(x.l+y.l,x.u+y.u)
    __radd__=__add__
    def __neg__(x): return I(-x.u,-x.l)
    def __sub__(x,y): return x+(-I(y))
    def __rsub__(x,y): return I(y)-x
    def __mul__(x,y):
        y=I(y)
        t=[a*b for a in (x.l,x.u) for b in (y.l,y.u)]
        return I(min(t)//S,-((-max(t))//S))
    __rmul__=__mul__
    def __truediv__(x,y):
        y=I(y)
        assert y.l>0
        return x*I(S*S//y.u,-((-S*S)//y.l))
    def sqrt(x):
        return I(isqrt(S*x.l),isqrt(S*x.u)+1)
    def inside(x,a,b,k):
        assert x.l*k>S*a and x.u*k<S*b
    def __repr__(x):
        return '[%d,%d] / 10^12'%(x.l*10**12//S,-((-x.u*10**12)//S))

def expneg(t):
    assert 0<=t.l<=t.u<=S
    z=v=I(1)
    for k in range(1,61):
        v=-v*t/k
        z+=v
    return z+I(-1,1) # alternating series, 1/61! < 10^-45
r=expneg(I(1)/2)
b=1-r*r
def nlog(x,y):
    # -log(1-x-iy); caller guarantees modulus < .61.
    u,v=I(1),I(0)
    a=c=I(0)
    for j in range(1,105):
        u,v=u*x-v*y,u*y+v*x
        a+=u/j
        c+=v/j
    # .61^105/(105*.39) < 10^-23
    e=I(-10**22,10**22)
    return a+e,c+e
L=nlog(r*r,0)[0]
def test(x):
    y=(1-x*x).sqrt()
    a,c=nlog(r*x,r*y)
    A,B=2*(L-a),-2*c
    U,V=r*(r-x)/b,-r*y/b
    D=(A*U+B*V)/(U*U+V*V)
    J,K=A-D*U,B-D*V
    # d/dx, holding D fixed
    e,f=1-r*x,r*y
    h=e*e+f*f
    s=-2*r*e/h+D*r/b
    t=-2*r*f/h
    return D,(J*J+K*K).sqrt(),2*(J*(s+t*x/y)+K*(t-s*x/y))
a=2494710208672*S//10**13
b1=2494710208673*S//10**13
left,right=test(I(a,a))[2],test(I(b1,b1))[2]
assert left.l>0 and right.u<0
D,K,_=test(I(a,b1))
D.inside(1489641486,1489641487,10**9)
K.inside(501151422,501151423,10**9)
assert (2*L-D*r*r/b).l>0
L.inside(458675,458676,10**6)
print('stationary point bracketed, D =',D,'K =',K,'regular =',L)
v=[100,55,32]
t=expneg(I(1)/3)
p=[r*r]
for _ in range(4): p.append(p[-1]*t)
R=sum(v[i]*v[j]*3*p[i+j]/(3+i+j) for i in range(3) for j in range(3))/sum(x*x for x in v)
assert 10000*R.l>5126*S
print('q >= 3 test =',R)

