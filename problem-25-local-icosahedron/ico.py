"""Rational interval certificate of the rotational icosahedral optima. Python standard library only."""
from math import isqrt
from collections import Counter
if not __debug__:raise RuntimeError('enable assertions')
B=10**26
def iv(a):return a if isinstance(a,I) else I(a*B,a*B)
class I:
    __slots__=('l','h')
    def __init__(self,l,h):
        assert type(l)==type(h)==int and l<=h
        self.l=l;self.h=h
    def __neg__(self):return I(-self.h,-self.l)
    def __add__(self,a):
        a=iv(a);return I(self.l+a.l,self.h+a.h)
    __radd__=__add__
    def __sub__(self,a):return self+(-a)
    def __rsub__(self,a):return a+(-self)
    def __mul__(self,a):
        if isinstance(a,int):return I(a*self.l,a*self.h) if a>=0 else I(a*self.h,a*self.l)
        s=(a.l*self.l,a.l*self.h,a.h*self.l,a.h*self.h)
        return I(min(s)//B,-((-max(s))//B))
    __rmul__=__mul__
    def __truediv__(self,a):
        a=iv(a);assert a.l>0
        return self*I(B*B//a.h,-((-B*B)//a.l))
    def __rtruediv__(self,a):return iv(a)/self
def sqrt(x):
    x=iv(x);assert x.l>=0
    return I(isqrt(B*x.l),isqrt(B*x.h)+1)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
g=(1+sqrt(5))/2
a=1/sqrt(2+g);b=g*a;d=1/(g*sqrt(3));f=g/sqrt(3)
p=(g-1)/2;D=(-g/2,-iv(1)/2,1/(2*g))
def reflect(x):
    v=2*dot(D,x)
    return tuple(h-v*k for h,k in zip(x,D))
def caps(n,c):
    return (c if n==72 else sqrt((c-p)/(1-p)),
            sqrt((1+c)/2) if n==72 else c,
            c if n==110 else sqrt((1+2*c)/3))
def poles(n,c):
    v,e,h=caps(n,c)
    x=(h-f*e)/d;y=(v-b*e)/a
    if n!=150:return (x,y,e)
    return (sqrt(1-e*e-y*y),y,e),(x,sqrt(1-e*e-x*x),e)
def equation(n,c):
    T=poles(n,c)
    if n!=150:return dot(T,T)-1
    return dot(T[0],reflect(T[1]))-c
def chamber(x):
    assert x[0].l>0 and x[1].l>0 and dot(x,D).l>0
def bracket(n,lo):
    c=I(lo*10**10,(lo+1)*10**10)
    e0=equation(n,I(c.l,c.l));e1=equation(n,I(c.h,c.h))
    assert (e0.l>0 and e1.h<0) or (e0.h<0 and e1.l>0)
    print(n,'root strictly between',lo,'and',lo+1,'times 1e-16')
    if n!=150:
        T=poles(n,c)
        chamber(T)
        if n==72:assert (caps(n,c)[0]-p-(1-p)*c*c).l>0
        if n==110:assert (c-f).l>0 and (c-(3*c*c-1)/2).l>0
        return
    P,Q=poles(n,c)
    chamber(P);chamber(Q)
    V,E,F=caps(n,c)
    assert (F-d*P[0]-f*P[2]).l>0 and (V-a*Q[1]-b*Q[2]).l>0
    assert (c-b).l>0
    for i in (0,1):assert (c-dot(P,Q)+2*P[i]*Q[i]).l>0
    paired(c,P,Q,V,F)
def paired(c,P,Q,V,F):
    # Independent horizontal coordinates for each representative.
    def patch(x,y):
        z=sqrt(1-x*x-y*y)
        if z.l>c.h or (a*y+b*z).l>V.h or (d*x+f*z).l>F.h:return
        h=dot((x,y,z),D)
        if h.h<0:return
        return x,y,z,h.h
    def one(x,z):
        # Expand S z in V,E,(x+P)/2 and S P in F,E,(z+Q)/2.
        mx,my,mz=[u+v for u,v in zip(x,P)]
        wx,wy,wz=reflect(z[:3])
        num=wy*mx-wx*my
        if mx.l<=0 or num.h>=0 or (a*(wz*mx-wx*mz)-b*num).h>=0:return False
        mx,my,mz=[u+v for u,v in zip(z,Q)]
        wx,wy,wz=reflect(P)
        num=wx*my-wy*mx
        return my.l>0 and num.h<0 and (d*(wz*my-wy*mz)-f*num).h<0
    def split(t):
        m=(t.l+t.h)//2
        return (I(t.l,m),I(m,t.h))
    L=2*B*(B-c.h)
    def diff(x,y):
        return sum(max(abs(u.l-v.h),abs(u.h-v.l))**2 for u,v in zip(x[:3],y[:3]))
    for odd in [False,True]:
        count=Counter();depth=0
        def rec(x,z,k):
            nonlocal depth
            depth=max(depth,k)
            if x is None or z is None:count['outside']+=1;return
            l=diff(x,z)
            if odd:l+=4*min(x[3]*z[3],x[0].h*z[0].h,x[1].h*z[1].h)
            if l<L:count['too close']+=1;return
            if odd and (one(x,z) or one(z,x)):
                count['chord']+=1;return
            assert k<100
            ix=max(range(4),key=lambda j:(x,z)[j//2][j%2].h-(x,z)[j//2][j%2].l)
            u,v=(x,z) if ix<2 else (z,x)
            for t in split(u[ix%2]):
                w=patch(u[0],t) if ix%2 else patch(t,u[1])
                rec(w,v,k+1)
        t=patch(I(0,36*B//100),I(0,53*B//100))
        rec(t,t,0)
        print('opposite' if odd else 'same','max depth',depth,dict(count))
if __name__=='__main__':
    bracket(72,9074861693320367)
    bracket(110,9390721909246768)
    bracket(150,9556560930836164)
