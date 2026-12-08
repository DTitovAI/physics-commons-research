"""Exact prism moments in Q(i,sqrt(3))[pi,1/pi] and rational endpoint margins."""
from fractions import Fraction as F
from functools import lru_cache
import math

# Sparse keys: pi exponent, sqrt(3) exponent mod 2, i exponent mod 2.
class E:
    def __init__(self,x=0):
        if isinstance(x,E):self.d=x.d.copy()
        elif isinstance(x,dict):self.d={k:F(v) for k,v in x.items() if v}
        else:self.d={(0,0,0):F(x)} if x else {}
    def __eq__(self,y):return self.d==E(y).d
    def __add__(self,y):
        a=self.d.copy()
        for k,v in E(y).d.items():a[k]=a.get(k,0)+v
        return E(a)
    __radd__=__add__
    def __neg__(self):return E({k:-v for k,v in self.d.items()})
    def __sub__(self,y):return self+(-E(y))
    def __rsub__(self,y):return E(y)+(-self)
    def __mul__(self,y):
        a={}
        for (p,r,i),v in self.d.items():
            for (q,s,j),w in E(y).d.items():
                k=(p+q,r^s,i^j)
                a[k]=a.get(k,0)+v*w*(3 if r&s else 1)*(-1 if i&j else 1)
        return E(a)
    __rmul__=__mul__
    def __truediv__(self,n):return self*F(1,n)

def pi(n):return E({(n,0,0):1})
rt=E({(0,1,0):1});I=E({(0,0,1):1})
@lru_cache(None)
def phase(p):
    a=E(1)
    for j in range(p%6):a=a*((1+I*rt)/2)
    return a
def inv(p):return -3*I*pi(-1)/p
@lru_cache(None)
def J(p,m):
    if p==0:return E(1)/(m+1)
    return (phase(p)-(m*J(p,m-1) if m else 1))*inv(p)
@lru_cache(None)
def M(p,q,a=0,b=0):
    """Integral on r,s>=0, r+s<=1, exponent i*pi*(pr+qs)/3."""
    assert a>=0 and b>=0 and a+b<=1
    if not q:
        if b:return (J(p,0)-2*J(p,1)+J(p,2))/2
        return J(p,a)-J(p,a+1)
    if b:return (phase(q)*(J(p-q,0)-J(p-q,1))-M(p,q))*inv(q)
    return (phase(q)*J(p-q,a)-J(p,a))*inv(q)
def integrate(f,h):
    tot=E()
    for (p,q),w in f.items():
        z=M(p,q)
        if h=='x':z=M(p,q,1,0)+M(p,q,0,1)/2-z/2
        if h=='y':z=rt*(M(p,q,0,1)-z/3)/2
        tot+=z*w
    return rt*tot/2
def prod(f,g,sign=1):
    out={}
    for (p,q),v in f.items():
        for (a,b),w in g.items():
            k=p+a,q+b
            out[k]=out.get(k,E())+v*w*sign
    return out
def plus(f,g):
    a=f.copy()
    for k,v in g.items():a[k]=a.get(k,E())+v
    return a
def trig(a,b,sine,sgn=1):
    # sin/cos(a*A+b*B), A=pi(2r+s-1)/3, B=pi*s.
    return {(2*a*j,(a+3*b)*j): (sgn*phase(-a*j)*(-j*I if sine else 1))/2 for j in [-1,1]}
def grad(f):
    return [{(p,q):v*I*pi(1)*(p if i==0 else (2*q-p)*rt/3)/3
             for (p,q),v in f.items()} for i in [0,1]]
def check_integrals():
    assert I*I==-1 and rt*rt==3 and phase(5)*phase(1)==1
    assert integrate({(0,0):E(1)},'one')==rt/4
    for p in range(-8,9):
        for q in range(-8,9):
            assert M(p,q)==M(q,p)
            assert M(p,q,0,1)==M(q,p,1,0)
    u=plus(trig(2,0,True),plus(trig(1,1,True),trig(1,-1,True)))
    v=plus(trig(2,0,False),plus(trig(1,1,False,-1),trig(1,-1,False,-1)))
    mu=16*pi(2)/9;U=3*rt/8
    for f in (u,v):
        assert integrate(f,'one')==0
        for p,q in f:
            assert F(p*p,9)+F((2*q-p)**2,27)==F(16,9)
    ux,uy=grad(u);vx,vy=grad(v)
    D=integrate(plus(prod(ux,vy),prod(uy,vx,-1)),'one')
    assert D==2*pi(1)
    w=5*pi(1)/3
    assert w*D==2*mu*U*(5*rt/6)
    for i,f in enumerate([u,v]):
        for j,g in enumerate([u,v]):
            ax,ay=grad(f);bx,by=grad(g)
            gg=plus(prod(ax,bx),prod(ay,by))
            for h in ['one','x','y']:
                s=int(i==j) if h=='one' else -int(i!=j) if h=='x' else int(i==j)*(2*i-1)
                a=integrate(prod(f,g),h)
                b=integrate(gg,h)
                assert a==U*s*(1 if h=='one' else 1215*pi(-3)/256)
                assert b==U*mu*s*(1 if h=='one' else 729*pi(-3)/256)
                assert (8*mu*a+17*b)/25==mu*U*s*(1 if h=='one' else 22113*pi(-3)/6400)
    print('Exact triangular moments: U=3*sqrt(3)/8, D=2*pi')
    print('Mixed coefficients: 1215/(256*pi^3), 729/(256*pi^3), 22113/(6400*pi^3)')
    print('Mass: 5*sqrt(3)/6')
def check_margins():
    # 3.14<pi<22/7, 1.732<sqrt(3)<1.733.
    dl,du=F(1732,1000),F(1733,1000)
    assert dl*dl<3<du*du
    pl,pu=F(314,100),F(22,7)
    assert 4*pl/du-5*pu/3>1 and 2*pl-5*pu/3>1
    cmin=F(22113,6400)/pu**3
    assert cmin>F(11,100)
    assert 5*dl/6>F(14,10) and 5*du/6<F(15,10)
    assert 24*cmin-F(15,10)>1
    d=F(1,1000); w=5*pu/3
    assert 12/dl<7 and w+7*(1+d)<13
    assert (w+F(1,2))*d<F(1,2)
    b=13*d
    e0=7*d*d+b*b/(1-b)
    assert e0<d/5
    # Explicit factorization inverse norm, then transfer through the material.
    invfull=(1+d)*(1+b/(1-b))**2*max(1/(1-b),1/(d-e0))
    assert invfull<2/d
    r=7*d
    loss=r*r/(F(1,2)-r)
    assert loss<d/8
    assert d/2-loss>3*d/8
    def sign(k):return 1 if k>0 else -1
    for bias in (1,-1):
        for t in (0,1):
            s=[sign(-bias*a*b-t*(a+b)*12*cmin/F(3,2)) for a in (-1,1) for b in (-1,1)]
            assert sum(s)==2*bias*t
            print('bias',bias,'t',t,'model signs',s,'half-signature',sum(s)//2)
    print('At |bias|=1/1000: full endpoint gap > 1/2000, spectral-cut endpoint gap > 3/8000')
if __name__=='__main__':
    assert __debug__
    check_integrals()
    check_margins()
