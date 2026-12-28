"""Rational vertex and interpolation certificate. Python 3.9+, stdlib."""
import sys
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from itertools import product

if not __debug__:
    raise SystemExit("Run with assertions enabled.")
C, W, K = F(4,25), F(51,50), F(7,100)
L0, L1 = F(81,100), F(867,1000)
Q = F(1,4)
def rootfloor(v):
    s = 10**14
    return F(isqrt((v.numerator*s*s)//v.denominator),s)
def rootceil(v):
    return rootfloor(v)+F(1,10**14)
def prelim():
    g = L0**2/4
    for i in range(40):
        p = (F(3,2)+4*L0**2-8*g)*F(2,9)
        assert p>F(1,2)
        e = (1-rootfloor(2*p-1))/2
        assert e<L0/2
        g = e*(L0-e)
    assert e<C
    # Derivative bound for the polar envelope on 0.195 <= d <= 1/4.
    v=F(195,1000)
    assert 72*(Q**2-F(24,1000))>72*v*v
    # |E'(T)|=1/[4 sqrt(1-d) sqrt(1+8d) (sqrt(1-d)+sqrt(1+8d))]
    # check small intervals to avoid any monotonicity assumption
    for j in range(1950,2500):
        r=rootfloor(1-F(j+1,10000))
        s=rootfloor(1+8*F(j,10000))
        assert 4*K*r*s*(r+s)>1
    print("Bootstrap and polar slope OK")

class Bound:
    """Majorants of |value|, |first|, |second| in one variable."""
    def __init__(self,v,d=0,h=0):
        self.v,self.d,self.h=map(F,(v,d,h))
        assert min(self.v,self.d,self.h)>=0
    def __neg__(self): return self
    def __add__(s,b):
        b=B(b)
        return Bound(s.v+b.v,s.d+b.d,s.h+b.h)
    __radd__=__add__
    __sub__=__add__
    __rsub__=__add__
    def __mul__(s,b):
        b=B(b)
        return Bound(s.v*b.v,s.d*b.v+s.v*b.d,s.h*b.v+2*s.d*b.d+s.v*b.h)
    __rmul__=__mul__
    def inv(s,lower):
        t=1/F(lower)
        return Bound(t,t*t*s.d,t*t*s.h+2*t*t*t*s.d*s.d)
    def cap(s,x):
        return Bound(min(s.v,F(x)),s.d,s.h)
def B(x):
    return x if isinstance(x,Bound) else Bound(abs(x))

def curvature(i):
    e,d,L=Bound(C,i==0),Bound(C,i==1),Bound(L1,i==2)
    # Each formula majorizes the corresponding branch of the proof.
    def single(e):
        u=Bound(C*(1-C)/2,e.d/2,e.d)
        p=Bound(1,4*u.d,4*u.h)
        l=Bound(1,e.d)
        a=(l+e*e*(4-6*e).inv(4-6*C)).cap(1)
        E=Q*2*e*e*(l-u).cap(1)*(l-u).cap(1)+Q*6*(u*e)*(u*e)
        x=Bound(F(85,100),10*e.d)
        f=(F(108,1000)+10*(L-L0).cap(L1-L0)+x*(F(524,1000)+x*(F(332,1000)+F(168,1000)*x)))
        return p,l,a,E,f
    p,l,a,E,f=single(e)
    q,m,b,D,j=single(d)
    S=(p-q).cap(2*C*(1-C))*Q
    g=d*(L-d).cap(L1)
    t=(Q*2*(p+q)-L*L).cap(F(35,100))
    r=S*(1-t).cap(F(103,100))+Q*d*d
    pen=((L+S)*g-r).cap(F(22,100))
    op=L*L+Q*14*C*(L-C).cap(L1-C)
    def row(p,q,f):
        z=(F(1,8)*(5*p-3)+Q*2*q-L*L+g).cap(F(48,100))
        return f*z
    main=Q*2*(row(p,q,f)+row(q,p,j))+W*(Q*op*(E+D)+pen*pen)
    # sqrt(1-e)/16 contributes less than 1/16 to the curvature.
    main=main+Bound(0,0,F(1,16))
    def up(a,e,m):
        return ((a-L).cap(F(19,100))*(L+m-e).cap(1+L1)*(a-e).inv(1-2*C)*m.inv(1-C)).cap(F(63,100))
    def low(l,d,b):
        k=l.inv(1-C)*(b-d).inv(1-2*C)
        return ((l-L-d).cap(F(19,100))*(L+b)*k+(2+(b-l+d).cap(2*C)*L.inv(L0))*g*k)
    U=[up(a,e,m),up(b,d,l)]
    R=[low(l,d,b),low(m,e,a)]
    # On active branches, 0 < upper-1/4 <= .63 and 0 < 1/4-lower <= 1.
    return (max((main+K*u*(Q+v).cap(1)).h for u in U for v in R),
            max((u*(Q+v).cap(1)).h for u in U for v in R))

@lru_cache(None)
def point(e):
    l=1-e
    p=1-2*e*l
    a=l+e*e/(4-6*e)
    u=e*l/2
    E=e*e*(l-u)**2/2+3*(u*e)**2/2
    z=10*(e-F(3,40))
    f=(108+z*(524+z*(-332+z*168)))/1000
    return l,p,a,E,f,rootfloor(l)
const=5*rootceil(F(3))/72
@lru_cache(None)
def vertex(e,d,L):
    l,p,a,E,f,r1=point(e)
    m,q,b,D,j,r2=point(d)
    f+=10*(L-L0)
    j+=10*(L-L0)
    def upper(a,e,m):
        return (a-L)*(L+m-e)/((a-e)*m)
    U=max(F(0),upper(a,e,m)-Q,upper(b,d,l)-Q)
    op=L*L+7*C*(L-C)/2
    t=(p+q)/2-L*L
    r=(p-q)*(1-t)/4+d*d/4
    S=L+(p-q)/4
    def opt(h):
        if h<=0:return F(0)
        g=max(F(0),min(d*(L-d),(r+h/(2*S*W))/S))
        return h*g-W*max(0,S*g-r)**2
    h=(f+j)/2
    def extra(l,d,b):
        z=(l-L-d)*(L+b)/(l*(b-d))
        y=(2+(b-l+d)/L)/(l*(b-d))
        return (2*K*U*(Q-z)+opt(h-2*K*U*y),U*(Q-z))
    v=const-(r1+r2)/16+W*op*(E+D)/4
    v+=(f*((5*p-3)/8+q/2-L*L)+j*((5*q-3)/8+p/2-L*L))/2
    y,z=extra(l,d,b),extra(m,e,a)
    base=opt(h)
    return (v+(base+max(base,y[0],z[0]))/2,max(0,y[1],z[1]))

def main():
    prelim()
    caps=[tuple(1+int(v) for v in curvature(i)) for i in range(3)]
    print("Coordinate curvature bounds",caps,flush=True)
    count=skip=0
    def test(box):
        nonlocal count,skip
        if box[0][0]>box[1][1]:
            skip+=1
            return
        vals=[vertex(*u) for u in product(*box)]
        score=[F(0)]*3
        for k,M in enumerate([0,F(24,1000)]):
            penalties=[caps[i][k]*(b-a)**2/8 for i,(a,b) in enumerate(box)]
            if max(v[k] for v in vals)+sum(penalties)>=M:
                score=[max(x,y) for x,y in zip(score,penalties)]
        if not max(score):
            count+=1
            return
        i=score.index(max(score))
        a,b=box[i]
        assert b-a>F(1,10**8),box
        mid=(a+b)/2
        for part in [(a,mid),(mid,b)]:
            test(box[:i]+[part]+box[i+1:])
    test([(F(0),C),(F(0),C),(L0,L1)])
    print("Certified boxes",count,"outside triangle",skip,"vertices",vertex.cache_info().currsize)
    print("Both strict scalar bounds verified.")
if __name__=="__main__":main()
