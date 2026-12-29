"""PC-15166. Interval primitives adapted from D. Titov, #10600 (PC-15167).
The weights, triangle comparisons, and boundary test below address PC-15166.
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
TUPLES=list(multisets(range(3),3))
TARGET=(0,1,2)
def hull(*args):return I(min(x.l for x in args), max(x.h for x in args))
def lo(x):return point(x.l)
def hi(x):return point(x.h)
def cap(x):return point(max(0,x.h))
def f(u):return 1/sqrt(1+sq(u))
def phi(a,u):return a/(sq(a)+sq(u))
def at(a,u):return atan(u/a)
def X(a,u):
    y=sq(u)/(1+sq(u))
    return u*f(u)/a*rel(y*((1-sq(a))/sq(a)))
@lru_cache(maxsize=50000)
def corner(a,v):
    b,u=point(a), point(v)
    d=at(b,u)
    return X(b,u)/d

def ratio(a,u):
    return I(corner(a.h,u.h).l,corner(a.l,u.l).h)
def distance(a,v):
    return at(a,v)-X(a,v)
def loss(a,u):
    if a.l>=u.h:
        return I(distance(hi(a),lo(u)).l,distance(lo(a),hi(u)).h)
    return I((distance(lo(a),lo(u))*lo(a)/hi(a)).l,
             (distance(lo(a),hi(u))*hi(a)/lo(a)).h)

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
def tangency(arr):
    def value(a,b,c):return sqrt(a*b*c/(a+b+c))
    return I(value(*map(lo,arr)).l,value(*map(hi,arr)).h)
def weights(u,a,D):
    F=f(u)
    g=HALF/3
    e=3*u*sq(D[0]-D[1])/1000
    bias=[2*e,-e,-e]
    l=[loss(b,u) for b in a]
    x=[d-y for d,y in zip(D,l)]
    p=[phi(b,u) for b in a]
    A=[(y+b)/z for y,b,z in zip(l,bias,x)]
    B=[(d-g)/z for d,z in zip(D,x)]
    K=sum(t*(F*z+F-1) for t,z in zip(p,A))/sum(t*(1-F*z) for t,z in zip(p,B))
    W=[1+y+K*z for y,z in zip(A,B)]
    assert all(w>0 for w in W)
    return W,1+K,bias

def closepair(u,a,D,M,s):
    # For 011 and 022, B'(U) = (D_b-D_c)*R (opposite sign for 022).
    # Differentiate (W(d)*f(U)-M)*sin(d)*cos(d)/U in d.
    t=hull(*s[1:])
    sn=sqrt((sq(u)+t)/(1+sq(u)))
    cs=sqrt((1-t)/(1+sq(u)))
    Lp=I((I(1)/6).l,(1/(6*(1-t)*sqrt(1-t))).h)
    L=1+t*I((I(1)/6).l,Lp.h)
    dx=cs*(L+2*(sq(u)+t)*Lp)
    w=1+(loss(hull(*a[1:]),u)+(M-1)*(hull(*D[1:])-HALF/3)-3*u*sq(D[0]-D[1])/1000)/(sn*L)
    wprime=(M-w*dx)/(sn*L)
    return (f(u)*wprime*sn*cs+(f(u)*w-M)*(sq(cs)-sq(sn)))/u

def tangent_ok(t,v,u,a,D,W,M,bias,s):
    if t==TARGET:return True
    F=f(u)
    step=v-u
    span=hull(v,u)
    # B'' on the entire segment.
    def second(i):
        y=a[i]
        return phi(y,span)*(-W[i]*span*f(span)*sq(f(span))-2*span*(W[i]*f(span)-M)/(sq(y)+sq(span)))
    linear=[(w*F-M)*phi(b,u) for w,b in zip(W,a)]
    h=sum(second(i) for i in t)/2
    b=sum(bias[i] for i in t)
    if b+step*sum(linear[i] for i in t)+sq(step)*h<0:return True
    if t in ((0,1,1),(0,2,2)):
        R=closepair(u,a,D,M,s)
        if h-R*sum(phi(a[i],span) for i in t)<0:return True
    # Integrate exactly in the deviations of D, bounding the change in f.
    if step>0 or step<0:
        r=I(0)
        for i in t:
            aa=a[i]
            y=aa/(sq(aa)+v*u)
            r+=(W[i]*F-M)*y*rel(sq(step*y))
        if b+step*r-sq(step)*lo(span)*f(hi(span))*f(hi(span))*f(hi(span))*sum(W[i]*phi(a[i],span) for i in t)/2<0:return True
    return sum(W[i]*X(a[i],v) for i in t)<HALF


def paid(a,W):
    B={}
    for i,j in multisets(range(3),2):
        def value(b,x,y):
            return sqrt((sq(b)*(x+y)+2*b*x*y)/(2*b+x+y))
        args=(a[0],a[i],a[j])
        m=value(*map(lo,args))
        B[i,j]=(m,W[i]*f(m),W[j]*f(m))
    return B

def check_vertex(t,v,a,W,B,stop,mem):
    # Only v <= u' <= stop needs inspection.
    i,j,k=t
    edges=list(combinations(t,2))
    kinds=set(t)
    def tab(b):
        if b not in mem:
            x=point(b)
            mem[b]=([at(y,x) for y in a],[w*ratio(y,x) for w,y in zip(W,a)])
        return mem[b]
    def plain(l,h):
        d,g=tab(l)
        if all(g[i]<1 for i in kinds):return True
        top,G=tab(h)
        mu=point(min(G[i].l for i in kinds))
        if mu.l<=S:
            if sum((W[i]*f(v)-mu)*phi(a[i],I(v.l,h)) for i in t)<0:return True
        candidates={min(S,g[i].h) for i in kinds}
        for y in candidates:
            m=point(y)
            if (m-1)*PI+2*sum(cap(g[i]-m)*top[i] for i in t)<0:return True
        return False
    def charged(l,h):
        d,g=tab(l)
        if all(g[i]<1 for i in kinds):return True
        top,G=tab(h)
        rows=[]
        for x,y in edges:
            m,w,z=B[x,y]
            C=2*top[0]+top[x]+top[y]-PI
            if h>=m.l and C.h>0:
                rows.append((x,y,w,z,hi(C)))
        # For each nonempty subset of receiving edges.
        for size in range(1,min(2,len(rows))+1):
            for sub in combinations(rows,size):
                left=list(edges)
                vals=[]
                length=PI
                for x,y,w,z,c in sub:
                    left.remove((x,y))
                    length-=c
                    vals.extend(((x,w),(y,z)))
                if all(g[x]<1 and g[y]<1 for x,y in left):continue
                for x,y in left:
                    vals.extend(((x,g[x]),(y,g[y])))
                for num in {min(w.h,S) for x,w in vals}:
                    m=point(num)
                    if (m-1)*length+sum(cap(w-m)*top[x] for x,w in vals)<0:break
                else:return False
        return True
    def verify(test,l,h,depth):
        if l>=h:return True
        if test(l,h):return True
        if depth>=8:return False
        mid=(l+h)//2
        return verify(test,l,mid,depth+1) and verify(test,mid,h,depth+1)
    if not verify(plain,v.l,stop,0):return 'plain'
    start=max(v.l,min(B[i,j][0].l for i,j in edges))
    if not verify(charged,start,stop,0):return 'charged'
    return ''
def box(p,b,c,rep=None):
    s=[side(p),b,c]
    u,a,D=geom(s)
    W,M,bias=weights(u,a,D)
    B=paid(a,W)
    if not all(y<1 and z<1 for m,y,z in B.values()):return 'rate'
    contacts=[]
    for t in TUPLES:
        v=tangency([a[i] for i in t])
        match=rep is not None and t.count(rep)==1
        if not match and not tangent_ok(t,v,u,a,D,W,M,bias,s):return ('contact',t)
        contacts.append(v)
    stop=75*S//100
    if not all(w*ratio(y,point(stop))<1 for w,y in zip(W,a)):return 'stop'
    mem={}
    for t,v in zip(TUPLES,contacts):
        fail=check_vertex(t,v,a,W,B,stop,mem)
        if fail:return fail,t
    return ''

def q(m):return I(m)/1000
def theta(n,u):return atan(sqrt(sq(u)+sq(sin(PI/n)))/cos(PI/n))
def lower(t,m):
    u=q(m)
    assert sum(theta(n,u) for n in t)<PI/2
    print(t,'u >',m,'/ 1000')

def excess(n,u,kind):
    x,y=PI/n,PI/(n+1)
    w=sqrt(sq(u)+sq(sin(x)))
    v=w/sin(x)
    if kind=='P':
        return n*theta(n,u)-(n+1)*asin(v*sin(y)/sqrt(1+sq(u)))-u+atan(u)
    return (n+1)*atan(v*sin(y)/cos(y))-n*theta(n,u)-atan(u)+u/(1+sq(u))

def certify(n,kind,lower,price):
    x,y=PI/n,PI/(n+1)
    s,c=sin(x),cos(x)
    r=sin(y)/s
    # Verify negative sign after multiplying the derivative by (1+u^2) w/u.
    def split(lo,hi):
        u=I(lo,hi)
        w=sqrt(sq(u)+sq(s))
        if kind=='P':
            g=n*c-(n+1)*sq(c)*r/sqrt(sq(c)+sq(w)*(1-sq(r)))-u*w
        else:
            # (1+u^2)/(1+u^2 r^2)=1+u^2(1-r^2)/(1+u^2 r^2)
            g=(n+1)*r*cos(y)*(1+sq(u)*(1-sq(r))/(1+sq(u)*sq(r)))-n*c-2*u*w/(1+sq(u))
        if g<0:return 1
        mid=(lo+hi)//2
        assert hi-lo>10**13,(kind,n,lo,hi,g)
        return split(lo,mid)+split(mid,hi)
    k=split(q(lower).l,q(578).h)
    e=excess(n,q(lower),kind)
    assert e<price,(kind,n,e,price)
    return k,e.h


def large():
    lower((12,12,12),476)
    lower((12,12,50),517)
    lower((14,14,14),517)
    lower((14,14,80),537)
    for kind,a,b,inc in [('P',476,12,800),('P',517,12,0),('C',517,14,400),('C',537,14,0)]:
        data=[certify(n,kind,a,I(inc)/1000000) for n in range(b,32)]
        print(kind,a,'through 31, derivative leaves',sum(k for k,e in data),
              'max upper numerator',max(e for k,e in data),'over',S)
    # no common slope at (4,6,24), in either problem
    u=geom(list(map(side,(4,6,24))))[0]
    def area(n,k,kind):
        x,y=PI/n,PI/k
        w=sqrt(sq(u)+sq(sin(x)))/sin(x)
        if kind=='P':return -k*asin(w*sin(y)/sqrt(1+sq(u)))
        return k*atan(w*sin(y)/cos(y))
    for kind in 'PC':
        low=area(4,5,kind)-area(4,4,kind)
        high=area(24,24,kind)-area(24,23,kind)
        assert low>high
        print(kind,'(4,6,24) incompatible slopes',low,high)

def orders(ns):
    n,m=ns # 0 as right endpoint means infinity
    return I(side(m).l,side(n).h)
def width(ns):
    return orders(ns).h-orders(ns).l
def split(ns,step):
    n,m=ns
    assert n!=m
    y=(n+step*(1+(m-n)//(2*step)) if m else n+step*max(1,n//(2*step)))
    return [(n,y-step),(y,m)]
def distinct(p,B,C,depth=0):
    assert depth<60
    if C[1] and C[1]<=B[0]:return 0
    if width(B)+width(C)<S//1000:
        failure=box(p,orders(B),orders(C))
        if not failure:return 1
        assert B[0]!=B[1] or C[0]!=C[1],(p,B,C,failure)
    if (width(B)>width(C) and B[0]!=B[1]) or C[0]==C[1]:
        return sum(distinct(p,d,C,depth+1) for d in split(B,2))
    return sum(distinct(p,B,d,depth+1) for d in split(C,2))

def repeated(p,rep,B,depth=0):
    # rep = index of singleton. Equal orders have equal weights.
    assert depth<60
    if width(B)<S//2000:
        y=orders(B)
        failure=box(p,side(p) if rep==2 else y,y,rep)
        if not failure:return 1
        assert B[0]!=B[1],(p,rep,B,failure)
    return sum(repeated(p,rep,d,depth+1) for d in split(B,1 if rep==2 else 2))


def thirteen():
    # Finite pairs by strict integer slopes.
    x,y=PI/13,PI/14
    for n in range(14,300,2):
        u=geom([side(13),side(n),side(n)])[0]
        def area(n,k):
            r=PI/n
            t=PI/k
            C=sqrt(1+sq(u/sin(r)))
            return k*atan(C*sin(t)/cos(t))
        A=[area(i,i+1)-area(i,i) for i in (13,n)]
        B=[area(i,i)-area(i,i-1) for i in (13,n)]
        assert max(a.h for a in A)<min(b.l for b in B)
    print('(13,n,n) integer slopes for even 14 through 298 passed')
    def strip(l,h):
        t=I(l,h)
        u,_,D=geom([side(13),t,t])
        d,b,_=D
        C=sqrt(1+sq(u/sin(x)))
        k=atan(C*sin(y)/cos(y))
        # Price at n, bounding asin(sqrt(t))/sqrt(t) by its integral.
        price=b-sqrt(sq(u)+t)*I(S,(1/sqrt(1-t)).h)/(1+sq(u))
        slope=k-y*C/(1+(sq(C)-1)*sq(sin(y)))
        if (0<price and slope<price and 14*k-13*d-price<I(14)/100000
            and 1/sq(C)<q(170) and q(500)<b and d<q(560) and b<k and k<d
            and k+2*b<HALF-q(155)/10 and k+d+b>HALF+q(155)/10
            and 2*k+b<HALF-q(155)/10 and 2*k+d>HALF+q(155)/10):
            return 1
        assert h-l>10**10,(l,h,d,b,k,price)
        m=(l+h)//2
        return strip(l,m)+strip(m,h)
    assert sin(q(450))>q(430) and cos(q(610))>q(810) and sq(cos(q(560)))>q(710)
    assert 2*q(710)*q(830)*q(430)*q(810)/sq(1-q(830)*sq(q(430)))>I(1)/2
    print('(13,n,n) boundary estimate for all n >= 300, intervals',strip(0,side(300).h))

def run():
    large()
    thirteen()
    for p,b,c in [(4,(6,6),14),(4,(8,8),10),(4,(10,0),12),
                  (6,(8,0),10),(8,(10,0),12),(10,(12,0),14)]:
        print('distinct',p,b,c,distinct(p,b,(c,0)),flush=True)
    for p in range(4,12):
        n=max(10 if p==4 else 8,2*(p//2+1))
        print('singleton first',p,n,repeated(p,0,(n,0)),flush=True)
    for p in (6,8,10):
        print('repeated first',p,p+1,repeated(p,2,(p+1,0)),flush=True)
    print('PASS')
if __name__=='__main__':run()

