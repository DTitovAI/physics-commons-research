"""Integer interval certificate for the example. Python 3.9+, no packages."""
import math
from functools import lru_cache
assert __debug__
P = 1 << 70

class I:
    __slots__ = ('l','h')
    def __init__(self,l,h=None):
        self.l,self.h = l,l if h is None else h
        assert self.l<=self.h
    def __neg__(a): return I(-a.h,-a.l)
    def __add__(a,b):
        if isinstance(b,int): return I(a.l+b*P,a.h+b*P)
        return I(a.l+b.l,a.h+b.h)
    __radd__ = __add__
    def __sub__(a,b): return a+(-b)
    def __rsub__(a,b): return -a+b
    def __mul__(a,b):
        if isinstance(b,int):
            return I(a.l*b,a.h*b) if b>=0 else I(a.h*b,a.l*b)
        v = a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h
        return I(min(v)//P,-((-max(v))//P))
    __rmul__ = __mul__
    def __truediv__(a,b):
        assert isinstance(b,int) and b>0
        return I(a.l//b,-((-a.h)//b))
    def zero(a): return a.l<=0<=a.h
    def midparts(a):
        c = (a.l+a.h)//2
        return I(a.l,c),I(c,a.h)
    def display(a,n=8):
        k=10**n
        def val(z):
            return ('-' if z<0 else '')+str(abs(z)//k)+'.'+str(abs(z)%k).zfill(n)
        return '['+val(a.l*k//P)+', '+val(-((-a.h*k)//P))+']'

@lru_cache(maxsize=50000)
def exp0(z):
    # exp Taylor degree 25. The absolute tail is at most 3/26!.
    assert abs(z)<=P and 3*P < math.factorial(26)
    a=I(P)
    for i in range(25,0,-1): a=1+(I(z)*a)/i
    return I(a.l-1,a.h+1)

def exp(a): return I(exp0(a.l).l, exp0(a.h).h)
def root(a):
    assert a.l>=0
    return I(math.isqrt(a.l*P),math.isqrt(a.h*P)+1)

def log_at(z):
    # Normalize to [1,2] and apply twice the atanh series.
    assert z>0
    if z<P: return log_at(2*z)-log_at(2*P)
    if z>2*P:
        assert z%2==0
        return log_at(z//2)+log_at(2*P)
    u=I((z-P)*P//(z+P),-((-(z-P)*P)//(z+P)))
    v=u*u
    s=I(0)
    for j in range(29,-1,-1): s=I(P)/(2*j+1)+v*s
    assert 3*P<3**61
    return (2*u)*s+I(0,1)
def log(a): return I(log_at(a.l).l,log_at(a.h).h)
def h(a): return -a*log(a)-(1-a)*log(1-a)
e=exp0(-P)
D=e*e*e*e/16
def entropy(a):
    r=root(a*a+4*D)
    return h(I(P//4)+(a+r)/2)+h(I(P//4)+(a-r)/2)-log(I(2*P))-a*log(I(3*P))

def mul(a,b):
    r,s,t,v=a
    w,x,y,z=b
    return r*w+s*y,r*x+s*z,t*w+v*y,t*x+v*z
def E(u,t):
    if u==0: return exp(t),I(0),I(0),exp(-t)
    return 1+t,u*t,-u*t,1-t
def J(a): return a[2],a[3],-a[0],-a[1]
def box(i,j,k,x,z,edge=False):
    y=1-x-z
    if y.h<0: return
    y=I(max(y.l,0),y.h)
    X,Y,Z=E(i,x),E(j,y),E(k,z)
    YX=mul(Y,X)
    A,C,N,D0=(e*t for t in mul(Z,YX))
    # G = 5 (4F - 1) - 2 with F*=7/20. N=M21=-B.
    G=5*(N*N-N+e*e*C)-2
    if not G.zero(): return
    a=(A*A+N*N-C*C-D0*D0)/4
    if edge: return a
    def deriv(V,b):
        dA,dC,dN,dD=(e*t*b for t in V)
        return (2*N-1)*dN+e*e*dC, A*dA+N*dN-C*dC-D0*dD
    fx,ax=deriv(mul(Z,mul(Y,J(X))),i-j)
    fz,az=deriv(mul(Z,J(YX)),k-j)
    if (fx*az-fz*ax).zero(): return a

def hull(items):return I(min(v.l for v in items),max(v.h for v in items))
patterns=[(-1,1,-1),(1,-1,1)]+[(i,0,k) for i in (-1,1) for k in (-1,1)]
def solve(depth):
    # Full triangle including all boundary arcs. Endpoints of edges are included.
    keep=[]
    count=0
    unit=I(0,P)
    zero=I(0)
    for seq in patterns:
        for part in range(4):
            stack=[(0,unit,unit)]
            while stack:
                level,x,t=stack.pop()
                if part==0: z=t
                elif part==1: z=zero
                elif part==2: z=1-x
                else: z=x; x=zero
                count+=1
                a=box(*seq,x,z,part!=0)
                if a is None:continue
                if level==depth:
                    keep.append((a,seq,part,x,z))
                    continue
                if part:
                    v=x if part!=3 else z
                    stack.extend((level+1,r,zero) for r in v.midparts())
                else:
                    stack.extend((level+1,r,s) for r in x.midparts() for s in t.midparts())
    print('boxes tested / retained:',count,len(keep))
    return keep

def bounds(keep):
    # All feasible offsets lie between extrema in this list.
    L=hull([v[0] for v in keep])
    print('offset enclosure:',L.display())
    # Cost has no interior minimum. Use exact (fixed point) endpoints.
    return min(entropy(I(L.l)).l,entropy(I(L.h)).l)

def wait(x,z):
    X=E(-1,x)
    Z=E(1,z)
    A,C,N,D0=(e*t for t in mul(Z,mul(E(0,1-x-z),X)))
    return 5*(N*N-N+e*e*C)-2,(A*A+N*N-C*C-D0*D0)/4

# Local uniqueness check on a box covering all minimizing times.
# A jet contains value, x, z, xx, xz, zz derivatives in that order.
def product(a,b):
    f,x,z,r,s,t=a
    g,X,Z,R,S,T=b
    return (f*g,x*g+f*X,z*g+f*Z,r*g+2*x*X+f*R,
            s*g+x*Z+z*X+f*S,t*g+2*z*Z+f*T)
def plus(*args):return tuple(sum(terms) for terms in zip(*args))
def times(a,b):return tuple(a*t for t in b)
def triple(a,b,c):return times(e,product(product(a,b),c))
def unique(x,z):
    n=I(0)
    one=(I(P),n,n,n,n,n)
    X=(x,I(P),n,n,n,n)
    Z=(z,n,I(P),n,n,n)
    px,mx=plus(one,X),plus(one,times(-1,X))
    pz,mz=plus(one,Z),plus(one,times(-1,Z))
    r,t=exp(1-x-z),exp(x+z-1)
    r=(r,-r,-r,r,r,r)
    t=(t,t,t,t,t,t)
    A=plus(triple(pz,r,px),triple(Z,t,X))
    C=plus(times(-1,triple(pz,r,X)),triple(Z,t,mx))
    B=plus(triple(Z,r,px),times(-1,triple(mz,t,X)))
    D0=plus(triple(Z,r,X),triple(mz,t,mx))
    _,a,b,c,d,h0=plus(product(B,B),B,times(e*e,C))
    _,u,v,w,h1,l=plus(product(A,A),product(B,B),times(-1,product(C,C)),times(-1,product(D0,D0)))
    # G*=B^2+B+exp(-2)C, W=4m, H=G*_x W_z - G*_z W_x
    Hx=c*v+a*h1-d*u-b*w
    Hz=d*v+a*l-h0*u-b*h1
    det=a*Hz-b*Hx
    assert not det.zero()
    print('Jacobian determinant enclosure:',det.display(6))

if __name__=='__main__':
    keep=solve(34)
    lower=bounds(keep)
    edge=bounds([v for v in keep if v[2]!=0])
    print('cost lower bound on pattern edges:',I(edge).display(11))
    # Integer bisection, taking dyadic endpoints near 0.48646445.
    x=I((P*981715)//100000000)
    lo,hi=48*P//100,49*P//100
    assert wait(x,I(lo))[0].h<0<wait(x,I(hi))[0].l
    for _ in range(43):
        m=(lo+hi)//2
        t=wait(x,I(m))[0]
        if t.h<0:lo=m
        elif t.l>0:hi=m
        else:break
    assert wait(x,I(lo))[0].h<0<wait(x,I(hi))[0].l
    z=I(lo,hi)
    assert (x+z).h<P
    upper=entropy(wait(x,z)[1]).h
    print('witness first, last:',x.display(12),z.display(12))
    print('optimal cost:',I(lower,upper).display(11))
    assert 308135216*P<lower*10**9<=upper*10**9<308135218*P
    assert edge*10**6>308173*P
    winners=[v for v in keep if v[2]==0 and entropy(v[0]).l<=upper]
    assert winners and all(v[1]==(-1,0,1) for v in winners)
    first=hull([r[3] for r in winners])
    last=hull([r[4] for r in winners])
    print('all optimizers (-1,0,1), first, last:',first.display(11),last.display(11))
    assert 98170*P<first.l*10**7<=first.h*10**7<98174*P
    assert 4864642*P<last.l*10**7<=last.h*10**7<4864647*P
    # Enlarge the hull to contain even the rounded rectangle in the theorem.
    unique(I(98170*P//10**7,98174*P//10**7+1),
           I(4864642*P//10**7,4864647*P//10**7+1))
