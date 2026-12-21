"""Exact interval sign checks plus independent finite-generator diagnostics."""
from fractions import Fraction as F
from itertools import product
from math import isqrt, cos, pi, exp, log

class I:
    def __init__(self,a,b=None):
        self.lo=F(a)
        self.hi=F(a if b is None else b)
        assert self.lo<=self.hi
    def __add__(x,y):
        y=as_i(y)
        return I(x.lo+y.lo,x.hi+y.hi)
    __radd__=__add__
    def __neg__(x):
        return I(-x.hi,-x.lo)
    def __sub__(x,y):
        return x+(-as_i(y))
    def __rsub__(x,y):
        return as_i(y)+(-x)
    def __mul__(x,y):
        y=as_i(y)
        vals=[p*q for p in (x.lo,x.hi) for q in (y.lo,y.hi)]
        return I(min(vals),max(vals))
    __rmul__=__mul__
    def __truediv__(x,y):
        y=as_i(y)
        assert y.lo>0
        return x*I(1/y.hi,1/y.lo)
def as_i(x):
    return x if isinstance(x,I) else I(x)
def data(q):
    p=2*q/(1+q*q)
    a=(p-q)/2
    v=p*q
    return [(1+v)*(a-v),v*(1-a)],[(1+v)*(1+v),-4*v,v]
def mult(f,g):
    h=[I(0) for _ in range(len(f)+len(g)-1)]
    for i,x in enumerate(f):
        for j,y in enumerate(g):
            h[i+j]+=x*y
    return h
s=10**16
v=isqrt(5*s*s)
assert v==22360679774997896
assert v*v<5*s*s<(v+1)**2
star=I(F(v,s)-2,F(v+1,s)-2)
qs=[I(F(1,8)),I(F(1,5)),star]
u=[data(q) for q in qs]
ell=[a[0]/b[0] for a,b in u]
assert ell[0].lo==ell[0].hi==F(31,1072)
assert ell[1].lo==ell[1].hi==F(1,70)
assert ell[2].lo<=0<=ell[2].hi
for j,i in [(1,0),(2,0),(2,1)]:
    f,g=u[j]
    h,l=u[i]
    a,b,c,d=[x-y for x,y in zip(mult(f,l),mult(h,g))]
    signs=[-a,-c,-d,a+b+c+d,b+8*c+48*d]
    assert min(p.lo for p in signs)>F(1,20000)
    print('pair',j+1,i+1,'all five margins > 1/20000 (exact)')

# Check the closed evolution equations pointwise on an eight-spin ring.
def vals(y):
    n=len(y)
    means=[sum(t*y[(i+k)%n] for i,t in enumerate(y)) for k in range(1,n)]
    return means+[sum((-1)**i*t*y[(i+1)%n] for i,t in enumerate(y))]
for y in product([-1,1],repeat=8):
    w=vals(y)
    rhs=[0]*len(w)
    for i in range(8):
        z=list(y)
        z[i-1],z[i]=z[i],z[i-1]
        rhs=[a+b-c for a,b,c in zip(rhs,vals(z),w)]
    assert rhs[0]==2*(w[1]-w[0])
    for j in range(1,6):
        assert rhs[j]==2*(w[j-1]+w[j+1]-2*w[j])
    assert rhs[-1]==-2*w[-1]
print('8-spin swap generator: 256 configurations OK')

def W(beta):
    return (1.5**beta+.5**beta)/2
def m(beta):
    return (1.5**beta*log(1.5)+.5**beta*log(.5))/(2*W(beta))
def compute(q):
    lo,hi=1.,8.
    for _ in range(70):
        b=(lo+hi)/2
        if (W(b)-1)/(W(b)+1)<q:
            lo=b
        else:
            hi=b
    p=2*q/(1+q*q)
    a=(p-q)/2
    v=p*q
    fs,gs=data(q)
    theta=[(j+.5)*pi/2048 for j in range(2048)]
    zs=[2*(1-cos(t)) for t in theta]
    for t,z in zip(theta[::73],zs[::73]):
        r=sum((-v)**k*(a*cos((2*k+.5)*t)-v*cos((2*k+1.5)*t)) for k in range(33))
        assert abs(r-cos(t/2)*(fs[0]+fs[1]*z)/(gs[0]+gs[1]*z+gs[2]*z*z))<1e-12
    def evaluate(time):
        integ=2*sum(exp(-2*time*z)*(1-z/4)*(fs[0]+fs[1]*z)/(gs[0]+gs[1]*z+gs[2]*z*z) for z in zs)/len(zs)
        if time==0:
            assert abs(integ-a)<1e-12
        return (m(1)*(integ+1.5*(p+q)*exp(-2*time))+(m(b)-m(1))*(3+2*p+q)*exp(-3*time))/4
    print('diagnostic beta %.6f'%b,'initial deficit %.7f'%evaluate(0))
    return [evaluate(t) for t in [0,100]]
x=[compute(float(q.lo)) for q in qs]
assert x[0][0]<x[1][0]<x[2][0] and x[0][1]>x[1][1]>x[2][1]>0
print('diagnostic: reversed order at t=100')
