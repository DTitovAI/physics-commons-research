"""PC-2434. Rational interval certificate. Python 3, standard library."""
from fractions import Fraction as Q
from math import isqrt
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING

class I:
    def __init__(self,l,h=None):
        self.l,self.h=Q(l),Q(l if h is None else h)
        assert self.l<=self.h
    def __neg__(self):return I(-self.h,-self.l)
    def __add__(self,b):
        b=box(b)
        return I(self.l+b.l,self.h+b.h)
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        b=box(b)
        u=[x*y for x in (self.l,self.h) for y in (b.l,b.h)]
        return I(min(u),max(u))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=box(b)
        assert not b.l<=0<=b.h
        return self*I(1/b.h,1/b.l)
    def __rtruediv__(self,b):return box(b)/self
    def __pow__(self,n):
        assert n>=0
        return self*self**(n-1) if n else I(1)
    def __repr__(self):
        def show(a,mode):
            with localcontext() as ctx:
                ctx.prec=14
                ctx.rounding=mode
                return str(Decimal(a.numerator)/Decimal(a.denominator))
        return '['+show(self.l,ROUND_FLOOR)+', '+show(self.h,ROUND_CEILING)+']'
def box(x):return x if isinstance(x,I) else I(x)
def root(x):
    assert x.l>0
    d=10**40
    def f(y):return isqrt((y.numerator*d*d)//y.denominator)
    return I(Q(f(x.l),d),Q(f(x.h)+1,d))
def expbounds(t):
    assert 0<t<6
    term=s=Q(1)
    for k in range(1,65):
        term*=t/k
        s+=term
    return s,s+(term*t/65)/(1-t/66)
def tanh(x):
    l=expbounds(2*x.l)[0]
    h=expbounds(2*x.h)[1]
    # Round out to keep expressions small.
    d=10**44
    return I(Q(((l-1)*d)//(l+1),d),Q(1+((h-1)*d)//(h+1),d))
def wilton(x):
    y=tanh(x)
    return y*y/(x*x*(3-y*y))
def jets(x,b):
    # Normalized Taylor coefficients of tanh, F=(r+b r^3)tanh r, omega.
    y=[tanh(x)]
    for n in range(4):
        y.append((int(n==0)-sum(y[i]*y[n-i] for i in range(n+1)))/(n+1))
    p=[x+b*x**3,1+3*b*x*x,3*b*x,b,I(0)]
    f=[sum(p[i]*y[n-i] for i in range(n+1)) for n in range(5)]
    w=[root(f[0])]
    for n in range(1,5):
        w.append((f[n]-sum(w[i]*w[n-i] for i in range(1,n)))/(2*w[0]))
    return [x*c for x,c in zip(w,[1,1,2,6,24])]
def check(name,x,lo,hi):
    print(name,x)
    assert Q(str(lo))<x.l<=x.h<Q(str(hi))
def coeff(m):
    return 11*9**m-4**m*(36*m*m-78*m+42)-(144*m*m-120*m+75)
assert list(map(coeff,range(1,6)))==[0,0,-1440,-8064,81216]
x=I('1.285234173341','1.285234173343')
l,r=I(x.l),I(x.h)
check("curvature(left)",jets(l,wilton(l))[2],-1,0)
check("curvature(right)",jets(r,wilton(r))[2],0,1)
b=I(wilton(r).l,wilton(l).h)
check("beta",b,'0.19678637462','0.19678637463')
w,v,cur,d3,d4=jets(x,b)
h=jets(2*x,b)
check("group speed",v,0,2)
check("third derivative",d3,'0.25','0.26')
check("fourth derivative",d4,'-0.121','-0.119')
check("mu prime",h[1]-v,'0.143','0.144')
g=x*tanh(x)
g2=2*x*tanh(2*x)
m1=w/g*(2*x*x-g*g2)/4
m2=g2/h[0]*(w/g)**2*(g*g+x*x)/8
check("i times ++ amplitude",m1+m2,0,3)
print("All interval tests passed.")
