"""Rational enclosures. Every stored endpoint is an integer multiple of 10^-230."""
import json
from pathlib import Path
from math import comb
S = 10**230
class I:
    __slots__ = ('a','b')
    def __init__(self,a,b=None):
        if b is None:
            assert type(a)==int
            self.a=self.b=a*S
        else:
            assert a<=b
            self.a=a
            self.b=b
    def __neg__(x):
        return I(-x.b,-x.a)
    def __add__(x,y):
        if type(y)==int: y=I(y)
        return I(x.a+y.a,x.b+y.b)
    __radd__=__add__
    def __sub__(x,y):
        return x+(-y)
    def __rsub__(x,y):
        return (-x)+y
    def __mul__(x,y):
        if type(y)==int: y=I(y)
        s=x.a*y.a,x.a*y.b,x.b*y.a,x.b*y.b
        return I(min(s)//S,-((-max(s))//S))
    __rmul__=__mul__
    def __truediv__(x,y):
        if type(y)==int: y=I(y)
        assert y.a>0
        return x*I((S*S)//y.b,-((-S*S)//y.a))
    def line(x,p):
        return x.a*10**p//S,-((-x.b*10**p)//S)
def box(label,x,p):
    print(label,x.line(p),"units of 1e-"+str(p))
def check_binomial():
    # Distribution and first two moments used in the polynomial step.
    for m in (3,8,17,32):
        for a in range(8):
            v=[comb(m,j)*a**j*(7-a)**(m-j) for j in range(m+1)]
            assert sum(v)==7**m
            assert sum(j*w for j,w in enumerate(v))==m*a*7**(m-1)
            assert sum((7*j-m*a)**2*w for j,w in enumerate(v))==m*a*(7-a)*7**m
    print("32 binomial mass, mean and variance checks passed")
assert __debug__, "Use Python without -O"
check_binomial()
class Z:
    __slots__=('x','y')
    def __init__(self,x,y):
        self.x=I(x) if type(x)==int else x
        self.y=I(y) if type(y)==int else y
    def __add__(z,w): return Z(z.x+w.x,z.y+w.y)
    def __sub__(z,w): return Z(z.x-w.x,z.y-w.y)
    def __mul__(z,p): return Z(z.x*p,z.y*p)
    def inv(z):
        d=z.x*z.x+z.y*z.y
        return Z(z.x/d,-z.y/d)
def ar(x,y,p): return x*(1-p)+y*p
def hm(x,y,p): return ar(x.inv(),y.inv(),p).inv()
a,b=Z(-4,1),Z(4,3)
M,C=Z(I(-22)/13,I(46)/13),Z(I(244)/485,I(3071)/485)
d=C-M
def score(z):
    w=z-M
    return (d.x*w.y-d.y*w.x)/(d.x*d.x+d.y*d.y)
nodes=json.loads(Path(__file__).with_name("tree.json").read_text())
vals=[]
for j,(l,r,u) in enumerate(nodes):
    assert all(type(i)==int for i in (l,r,u)) and -1<=l<j and -1<=r<j
    if j+1==len(nodes):
        assert u==r==-1 and l>=0
        g=vals[l][0]
        p=1-(I(2)/5)/g
        box("last dilution",p,14)
    else:
        assert 0<=u<=10**6
        p=I(u)/10**6
    assert 0<p.a<=p.b<S
    if l==-1:
        assert r==-1
        f,x,y,h=p,ar(b,a,p),hm(b,a,p),1
    else:
        f,x,y,h=vals[l]
        if r==-1:
            f,x,y,h=f*(1-p),ar(x,b,p),hm(y,b,p),h+1
        else:
            g,X,Y,H=vals[r]
            f,x,y,h=ar(f,g,p),ar(x,Y,p),ar(y,X,p),1+max(h,H)
    assert x.y.a>0 and y.y.a>0
    vals.append((f,x,y,h))
assert f.a*5<=S*2<=f.b*5
z=(x+y)*(I(1)/2)
print("nodes",len(nodes),"depth after symmetrization",h+1)
for name,t in (("phase a",f),("Re z",z.x),("Im z",z.y),("projection",score(z))):
    box(name,t,15)
assert score(z).a*10**6>254343*S
