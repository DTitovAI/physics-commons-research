"""PC-91068. Exhaustive fixed point intervals, integer operations only."""
from math import isqrt
from functools import lru_cache
from collections import Counter

S = 1 << 49

class I:
    __slots__ = ('l','u')
    def __init__(self,l,u=None):
        self.l=l
        self.u=l if u is None else u
    def __add__(a,b):
        if type(b) is int: return I(a.l+b*S,a.u+b*S)
        return I(a.l+b.l,a.u+b.u)
    __radd__=__add__
    def __neg__(a): return I(-a.u,-a.l)
    def __sub__(a,b): return a+(-b)
    def __rsub__(a,b): return b+(-a)
    def __mul__(a,b):
        if type(b) is int:
            return I(a.l*b,a.u*b) if b>=0 else I(a.u*b,a.l*b)
        p=a.l*b.l,a.l*b.u,a.u*b.l,a.u*b.u
        return I(min(p)//S,-(-max(p)//S))
    __rmul__=__mul__
    def inv(a):
        if a.u<0: return -(-a).inv()
        assert a.l>0
        return I(S*S//a.u,-(-S*S//a.l))
    def __truediv__(a,b):
        if type(b) is int:
            assert b>0
            return I(a.l//b,-(-a.u//b))
        return a*b.inv()
    def sq(a):
        return I(0 if a.l<=0<=a.u else min(a.l*a.l,a.u*a.u)//S,
                 -(-max(a.l*a.l,a.u*a.u)//S))
    def nonnegroot(a):
        assert a.u>=0
        return I(isqrt(max(0,a.l)*S),isqrt(a.u*S)+1)
    def cut(a,b):
        lo=max(a.l,b.l); hi=min(a.u,b.u)
        if lo>hi:raise Empty
        return I(lo,hi)
    def halves(a):
        m=(a.l+a.u)//2
        assert a.l<m<a.u
        return I(a.l,m),I(m,a.u)
    def mag(a):return max(-a.l,a.u)
    def gap(a):return max(0,a.l,-a.u)

class Empty(Exception):pass

def frac(p,q):return I(p*S)/q
unit=I(-S,S)
one=I(S)
zero=I(0)
# p(x) = 92160*P(x), P monic. Evaluate S^5 p(z/S) exactly.
def poly(z):
    return ((((92160*z+23040*S)*z-50880*S*S)*z-5520*S**3)*z+6719*S**4)*z
def deriv(z):
    return (((460800*z+92160*S)*z-152640*S*S)*z-11040*S**3)*z+6719*S**4
def cutpoints():
    r=[-S,-S//2,0,S//3,S]
    lo=[I(-S)]
    for l,h in zip(r,r[1:]):
        positive=deriv(l)>0
        assert positive!=(deriv(h)>0) and deriv(h)*deriv(l)<0
        while h-l>1:
            m=(h+l)//2
            if (deriv(m)>0)==positive:l=m
            else:h=m
        lo.append(I(l,h))
    return lo+[I(S)]
cp=cutpoints()
def value(x):
    return ((((92160*x+23040)*x-50880)*x-5520)*x+6719)*x
window=I(max(value(cp[i]).l for i in (0,2,4)),min(value(cp[i]).u for i in (1,3,5)))
@lru_cache(maxsize=2048)
def inverse(j,y):
    # Extend monotonically by clamping outside the range on this branch.
    l,r=cp[j].l,cp[j+1].u
    target=y*S**4
    while r-l>1:
        m=(l+r)//2
        if m<=cp[j].u: l=m; continue
        if m>=cp[j+1].l: r=m; continue
        if (poly(m)<target) != bool(j%2): l=m
        else:r=m
    return max(cp[j].l,l-1),min(cp[j+1].u,r+1)
@lru_cache(maxsize=1024)
def setup(left,right):
    t=[]
    for j in range(5):
        l,r=(right,left) if j%2 else (left,right)
        t.append(I(inverse(j,l)[0],inverse(j,r)[1]))
    h=[(1-z.sq()).sq() for z in t]
    assert all(x.l>-S and x.u<S for x in t)
    return t,h
# complex intervals
def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def add(a,b):return a[0]+b[0],a[1]+b[1]
def norm2(a):return a[0].sq()+a[1].sq()
def minors(t,h,u,v):
    cols=[]
    for z,w,x,y in zip(t,h,u,v):
        # x+iy = h exp(2 i theta). Column scaled by 16.
        g=(1+z)/(1-z)
        a=(z-1)*g.sq()
        b=(z+1)/g.sq()
        pr=(a*x+(z+1)*w,a*y)
        qr=(b*x+(z-1)*w,-b*y)
        rr=add(((z-1)*pr[0],(z-1)*pr[1]),((z+1)*qr[0],(z+1)*qr[1]))
        cols.append(((w,zero),pr,qr,rr))
    # Two-row minors.
    A={};B={}
    for i in range(5):
        for j in range(i+1,5):
            x,y=cols[i],cols[j]
            A[i,j]=sub(mul(x[0],y[1]),mul(y[0],x[1]))
            B[i,j]=sub(mul(x[2],y[3]),mul(y[2],x[3]))
    def pair(i,j,k,l):
        return add(mul(A[i,j],B[k,l]),mul(A[k,l],B[i,j]))
    rng=None
    for m in (2,0,4,1,3):
        i,j,k,l=[z for z in range(5) if z!=m]
        a=add(sub(pair(i,j,k,l),pair(i,k,j,l)),pair(i,l,j,k))
        e=norm2(a)
        rng=e if rng is None else rng.cut(e)
def nz(z):
    return z[0].gap()>0 or z[1].gap()>0
def ranks(t,h,u,v):
    # At most two of the five values of cos(theta) can vanish.
    if sum(u[i].l<=-h[i].l and v[i].gap()==0 for i in range(5))>=3:return False
    # Columns of the order-one modes, up to nonzero complex scaling.
    # D+/-iE gives (t+1) exp(i theta), (t-1) exp(-i theta).
    # C gives (3t^2-1)c+2i t s.
    p=[];q=[];r=[]
    for z,w,x,y in zip(t,h,u,v):
        a=z+1; b=z-1
        p.append((a*x,a*y))
        q.append((b*w,zero))
        r.append(((3*z-1)*p[-1][0]+(3*z+1)*q[-1][0],(3*z-1)*p[-1][1]))
    # Pair independence by modulus, or by the first two entries.
    g={}
    for i in range(5):
        for j in range(i+1,5):
            g[i,j]=sub(mul(p[i],q[j]),mul(p[j],q[i]))
            if t[i].u>=t[j].l and not nz(g[i,j]):return False
    need=set(range(5))
    for i,j,k in ((0,2,4),(0,1,3),(1,2,4),(1,3,4),(0,1,4),
                  (0,2,3),(0,3,4),(0,1,2),(1,2,3),(2,3,4)):
        if need.issubset((i,j,k)):continue
        det=add(sub(mul(g[i,j],r[k]),mul(g[i,k],r[j])),mul(g[j,k],r[i]))
        if nz(det):
            need.intersection_update((i,j,k))
            if not need:return True
    return False

def trial(box,sign,depth):
    param,u2,u4=box
    t,h=setup(param.l,param.u)
    u=[None,h[1]*u2,None,h[3]*u4,None]
    v=[None,h[1]*(1-u2.sq()).nonnegroot(),None,h[3]*(1-u4.sq()).nonnegroot()*sign,None]
    # u=h cos, v=h sin. Moments of h+u, with zeroth sum h.
    for i,j,k in ((0,2,4),(4,0,2),(2,0,4)):
        den=(t[i]-t[j])*(t[i]-t[k])
        val=frac(46,105)+t[j]*t[k]*sum(h)
        for l in (1,3):val=val-(t[l]-t[j])*(t[l]-t[k])*(h[l]+u[l])
        u[i]=(val/den-h[i]).cut(I(-h[i].u,h[i].u))
    ends=[]
    for i in (0,2,4):
        sq=h[i].sq()-u[i].sq()
        if sq.u<0: raise Empty
        ends.append(sq.nonnegroot())
    for sg in (1,-1):
        v[2]=sg*ends[1]
        try:
            for i,k,r in [(0,4,ends[0]),(4,0,ends[2])]:
                v[i]=sum((t[k]-t[l])*v[l] for l in (1,2,3))/(t[i]-t[k])
                if v[i].mag()<r.l or v[i].gap()>r.u:raise Empty
                v[i]=v[i].cut(I(-r.u,r.u))
            if depth>=15 and ranks(t,h,u,v):minors(t,h,u,v)
        except Empty:
            continue
        return False
    return True
def run(maxdepth,modes):
    hits=Counter()
    def visit(box,sign,d):
        try:
            if trial(box,sign,d):
                hits[d]+=1;return
        except Empty:
            hits[d]+=1;return
        if d>=maxdepth:
            print('unresolved',d,[(x.l/S,x.u/S) for x in box],sign)
            raise RuntimeError
        j=modes[d%len(modes)]
        for part in box[j].halves():visit(box[:j]+(part,)+box[j+1:],sign,d+1)
    for sign in (1,-1):
        visit((window,unit,unit),sign,0)
    print('exhausted',sum(hits.values()),'boxes; maximum depth',max(hits))
    print('counts by depth',sorted(hits.items()))
if __name__=='__main__':
    assert all(w.u-w.l<=1 for w in cp)
    print("Connected height branches covered, including critical endpoints.")
    run(75,(0,1,2))
