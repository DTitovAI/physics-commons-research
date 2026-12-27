"""PC-15167. Integer enclosure certificate, Python 3.9+, no dependencies.
Run with python3 -I -B check.py. All tests are strict. See proof.md.
"""
from math import isqrt
from functools import lru_cache
from collections import Counter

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

def geom(ninv, qinv):
    # n=2p. ninv=1/n, qinv=1/q. u=sinh(half side).
    A,B = 2*PI*ninv,PI*qinv
    v = sqrt(1-sq(sin(B))-sq(sin(A)))/(1+cos(A))
    return v/sqrt(1-sq(v))

def poly(n,u):
    # Half area plus pi. Return the forward drop and the backward drop.
    t = sin(PI/n)
    C = sqrt((1+sq(u/t))/(1+sq(u)))
    def F(m):
        return m*asin(C*sin(PI/m))
    v = F(n)
    f = v-F(n+1)
    if C*sin(PI/(n-1)) > 1:
        return f,I(100)  # An arbitrary finite restriction when N-1 is impossible.
    return f,F(n-1)-v

def D(c,u): return atan(u/c)
def X(c,u):
    v = u/(c*sqrt(1+sq(u)))
    # At c=1 use the continuous extension. Intersect c^2 with [0,1].
    e = 1-sq(c)
    return v*rel(sq(v)*I(max(0,e.l),e.h))
def height(c,w,u): return w*X(c,u)/D(c,u)
def C(t,u):
    # c = tanh(radius), t = 1/(number of sides).
    x = PI*t
    v = u*cos(x)/sqrt(sq(u)+sq(sin(x)))
    return I(v.l,min(S,v.h))


def weight_test(a,b,k):
    if not (0 < a < b): return False
    u0,u3 = a/sqrt(I(3)),b/sqrt(I(3))
    u1 = a*sqrt(b/(2*a+b))
    u2 = b*sqrt(a/(a+2*b))
    z = sqrt(a*b)
    m = a*sqrt((a+3*b)/(3*a+b))
    U = (u0,u1,u2,u3)
    if not (u1 < a < m < z and u2 < m): return False
    # Solve the two intersections with the adjacent lines. Use their midpoint.
    def row(i):
        return (3-i)*X(a,U[i]), i*X(b,U[i])
    rows = [row(j) for j in range(4)]
    def cross(i):
        A,B = rows[i]
        E,F = rows[i+1]
        det = A*F-B*E
        if not det > 0: return None
        return (F-B)*(PI/2)/det, (A-E)*(PI/2)/det
    t = cross(k-1)
    v = cross(k)
    if t is None or v is None: return False
    x,y = (t[0]+v[0])/2,(t[1]+v[1])/2
    def ha(u): return height(a,x,u)
    def hb(u): return height(b,y,u)
    if not (0 < x < y < sqrt(1+sq(a))): return False
    if not all(A*x+B*y < PI/2 for i,(A,B) in enumerate(rows) if i!=k):
        return False
    if not (ha(u1) < 1 and hb(z) < 1 and ha(m)+hb(m) < 2
            and x/sqrt(1+sq(a)) < ha(z)): return False
    # An upper bound on E_i on an interval using decreasing h_a,h_b.
    # loss=1 allows an aa edge debit, loss=2 two ab edge debits.
    def bound(i,left,right,loss,depth=0):
        sl,sr = point(left.l),point(right.h)
        assert sl.h < sr.l
        hb0 = hb(sl)
        if hb0 < 1: return True
        B = D(b,sr)
        cost = I(0)
        if loss:
            A = D(a,sr)
            cost = 4*A-PI if loss==1 else 2*(3*A+B-PI)
            cost = point(max(cost.h,0))
        free = PI-2*i*B-cost
        if free > 0 and free*(ha(sl)-1) + 2*i*B*point(max(0,hb0.h-S)) < 0:
            return True
        if depth >= 10: return False
        mid = point((sl.l+sr.h)//2)
        return (bound(i,sl,mid,loss,depth+1) and
                bound(i,mid,sr,loss,depth+1))
    for i,end in [(1,a),(2,m)]:
        start = U[i]
        if not ha(start)*sqrt(1+sq(start)) > y:
            if i == k or not bound(i,start,end,0): return False
    return bound(1,a,m,1) and bound(2,m,z,2)

def finite(n,q):
    t,v = I(1)/n,I(1)/q
    u = geom(t,v)
    f,g = poly(n,u)
    h,j = poly(q,u)
    if f < g and h < j and f < j and h < g:
        return 'polygon'
    a,b = C(t,u),C(v,u)
    assert n != q
    if n>q: a,b=b,a
    assert weight_test(a,b,1 if n<q else 2), (n,q)
    return 'angles'

def tail(n,first,cnt):
    # n is the smaller count, first means this is 2p. The opposite
    # count is at least 64, with inverse ranging from 0 to 1/64.
    def check(lo,hi,level):
        r = I(lo,hi)
        l = I(1)/n
        u = geom(l,r) if first else geom(r,l)
        assert I(0)<u<1
        if n >= 12:
            assert u > I(2)/5
            f,g = poly(n,u)
            price = u-atan(u)
            ok = f < price < g
        else:
            ok = weight_test(C(l,u),C(r,u),1 if first else 2)
        if not ok:
            assert level < 26,(n,first,lo,hi)
            mid = (lo+hi)//2
            check(lo,mid,level+1)
            check(mid,hi,level+1)
        else:
            cnt['polygon' if n >= 12 else 'angles'] += 1
    check(0,(I(1)/64).h,0)

def guards():
    # Fixed adversarial example. (6,6,12) has incompatible half-area prices.
    t,v = I(1)/6,I(1)/12
    u = geom(t,v)
    a,b = C(t,u),C(v,u)
    assert I(297)/1000 < u < I(298)/1000
    gap = poly(6,u)[0]-poly(12,u)[1]
    assert I(45)/100000 < gap < I(46)/100000
    def residual(w): return 2*D(a,w)+D(b,w)-PI/2
    ok = residual(u)
    bad = residual(u/sqrt(1+sq(u)))
    assert -10000 < ok.l <= 0 <= ok.h < 10000
    assert -I(54)/1000 < bad < -I(53)/1000
    assert finite(6,12)=="angles"
    print("p=3, q=12: price obstruction and normalization guards passed")

def main():
    print("PC-15167 strict interval certificate")
    guards()
    count = Counter()
    for n in range(6,64,2):
        for q in range(4,64):
            if 4*q+2*n >= n*q: continue
            if min(n,q) >= 32: continue
            count[finite(n,q)] += 1
    print("Finite rectangle:",sorted(count.items()))
    boxes = Counter()
    for n in range(4,32):
        tail(n,False,boxes)
        if n>=6 and n%2==0: tail(n,True,boxes)
    print("Infinite strips, closed subintervals:",sorted(boxes.items()))
    print("OK. q=3 and n,q >= 32 are analytical cases in the proof.")

if __name__=='__main__': main()

