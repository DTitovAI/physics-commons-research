"""Fixed-point interval primitives from D. Titov, issue 13885, check.py.
Scale 10^22. All public tests assume assertions enabled.
"""
from math import isqrt
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Run without optimization")
S = 10**22

class I:
    """Endpoints in units of 1/S. I(m) coerces an integer; I(l,h) uses raw units."""
    __slots__ = ("l", "h")
    def __init__(self, l, h=None):
        if h is None:
            l = h = l*S
        assert type(l) is int and type(h) is int and l <= h
        self.l, self.h = l, h
    def __repr__(self):
        return 'I(%d,%d)' % (self.l, self.h)
    def __neg__(self):
        return I(-self.h,-self.l)
    def __add__(self, v):
        if type(v) is int: v = I(v)
        return I(self.l+v.l,self.h+v.h)
    __radd__ = __add__
    def __sub__(self, v):
        return self + (-v)
    def __rsub__(self, v):
        return -self + v
    def __mul__(self, v):
        if type(v) is int: v = I(v)
        if self.l >= 0 and v.l >= 0:
            return I(self.l*v.l//S, -(-self.h*v.h//S))
        ends = self.l*v.l,self.l*v.h,self.h*v.l,self.h*v.h
        return I(min(ends)//S,-(-max(ends)//S))
    __rmul__ = __mul__
    def __truediv__(self, v):
        if type(v) is int: v = I(v)
        assert v.l > 0
        return self * I(S*S//v.h, -(-S*S//v.l))
    def __rtruediv__(self,v):
        return I(v)/self
    def __lt__(self,v):
        return self.h < (I(v).l if type(v) is int else v.l)
    def __gt__(self,v):
        return self.l > (I(v).h if type(v) is int else v.h)

def sq(x): return x*x

def sqrt(x):
    assert x.l >= 0
    return I(isqrt(x.l*S), isqrt(x.h*S)+1)

def point(n): return I(n,n)

# A(y) = atan(sqrt(y))/sqrt(y) with A(0)=1. Apply half angles,
# then use the alternating Taylor series. This function decreases.
@lru_cache(maxsize=50000)
def relpoint(y):
    assert y >= 0
    lo = hi = y
    c = d = S
    while hi*32 > S:
        l = S+isqrt(S*(S+lo))
        h = S+isqrt(S*(S+hi))+1
        c, d = 2*c*S//h, -(-2*d*S//l)
        lo, hi = lo*S*S//(h*h), -(-hi*S*S//(l*l))
    # Terms j=0..16. Tail lies between -1/S and 0.
    a,b = S//33, -(-S//33)
    for k in range(31,0,-2):
        assert a >= 0
        a,b = S//k + (-hi*b//S), -(-S//k) - lo*a//S
    return I(c,d)*I(a-1,b)

def rel(y):
    return I(relpoint(y.h).l,relpoint(y.l).h)
def atan(x):
    assert x.l >= 0
    return I((point(x.l)*relpoint(x.l*x.l//S+1)).l,
             (point(x.h)*relpoint(x.h*x.h//S)).h)
PI = 16*atan(I(1)/5)-4*atan(I(1)/239)
assert 31415*S < (PI*10000).l and (PI*10000).h < 31416*S
def asin(x):
    return atan(x/sqrt(1-sq(x)))

@lru_cache(maxsize=20000)
def sinpoint(v):
    assert 0 <= v <= 11*S//10
    # Taylor through degree 25, tail <= 1.1^27/27! < 1/S.
    x = point(v)
    z = sq(x)
    t, total = x, x
    for j in range(2,26,2):
        t = -t*z/(j*(j+1))
        total += t
    return total+I(-1,1)

def sin(x): return I(sinpoint(x.l).l,sinpoint(x.h).h)
def cos(x): return sqrt(1-sq(sin(x)))


from itertools import combinations_with_replacement as multisets, combinations
HALF=PI/2
def hull(*args):return I(min(x.l for x in args), max(x.h for x in args))
def lo(x):return point(x.l)
def hi(x):return point(x.h)
def cap(x):return point(max(0,x.h))
@lru_cache(maxsize=4000)
def side(n):return sq(sin(PI/n)) if n else I(0)
@lru_cache(maxsize=50000)
def root(s):
    # s_i = sin^2(pi / n_i) in units 1/S.  Tangent addition.
    L,R=0,S*58//100
    while R-L>200:
        w=(L+R)//2
        b=[isqrt(((w*w+S*t)*S)//(S-t)) for t in s]
        val=lambda c:sum((x+c)*(y+c) for x,y in combinations(b,2))
        if val(1)<S*S:L=w
        elif val(0)>S*S:R=w
        elif val(0)==S*S:R=w
        else:
            # Only use certified endpoints.
            break
    return I(L,R)
def geom(s):
    u=I(root(tuple(t.h for t in s)).l,root(tuple(t.l for t in s)).h)
    assert u>0 and u<I(58)/100
    def val(t,v):return sqrt((1-t)/(1+t/sq(v)))
    a=[I(val(hi(t),lo(u)).l,min(S,val(lo(t),hi(u)).h)) for t in s]
    D=[atan(sqrt((sq(u)+t)/(1-t))) for t in s]
    return u,a,D
