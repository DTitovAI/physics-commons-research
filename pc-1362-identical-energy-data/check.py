"""Full finite-state test of the energy reduction, no spectral quadrature.
32,768 joint configurations including each of the nine binary labels.
Integer transition weights, exact powers of the forward generator.
"""
from fractions import Fraction as F

N=6
spins=range(N)
groups=[]
k=N
for i in spins:
    m=2-(i%2)
    groups.append(tuple(range(k,k+m)))
    k+=m
size=1<<k
scale=25600
lams=[109,131,123,177,159,187]  # rates divided by 100
def active(x,i):
    return ((x>>i)^(x>>((i+1)%N)))%2==(i%2)

def counts(x):
    labels=[u for i in spins if active(x,i) for u in groups[i]]
    return sum((x>>u)&1 for u in labels),len(labels)

observable=list(map(counts,range(size)))

def event(kind,i,sign):
    j=(i+1)%N
    if kind=='swap':bonds=[(i-1)%N,j]; rate=100
    if kind=='reset':bonds=[(i-1)%N,i]; rate=100
    if kind=='labels':bonds=[i]; rate=lams[i]
    mask=sum(1<<u for h in bonds for u in groups[h])
    if kind=='reset':mask+=1<<i
    keys=[]
    out=[]
    for x in range(size):
        # Group initial mass by the coordinates retained after the event.
        y=x
        if kind=='swap' and ((x>>i^x>>j)&1)!=(sign==-1):
            y^=(1<<i)|(1<<j)
        keys.append(y&~mask)
        # Transition probability times scale computed at the destination.
        v=rate*(128 if kind=='reset' else 256)
        for h in bonds:
            for u in groups[h]:
                if active(x,h):v=(v//4)*(3 if x&(1<<u) else 1)
                else:v//=2
        out.append((x&~mask,v))
    totals={}
    for key,v in out:totals[key]=totals.get(key,0)+v
    assert set(totals.values())=={256*rate} and set(totals)==set(keys)
    return keys,out

def gen(sign):
    ops=[event(typ,i,sign) for typ in ('swap','reset','labels') for i in spins]
    total=256*(N*200+sum(lams))
    def apply(source):
        result=[-total*v for v in source]
        for keys,out in ops:
            marginal=[0]*size
            for k,v in zip(keys,source):marginal[k]+=v
            for i,(k,v) in enumerate(out):result[i]+=v*marginal[k]
        assert sum(result)==0
        return result
    return apply

def gibbs(b):
    return [3**(b*h)*2**(b*(9-n)) for h,n in observable]

def test(sign,b,apply):
    # Reduced finite ring formula from the bond expansion conditioned on even parity.
    a,r=F(1),F(1)
    W=F(3**b+1,2**(b+1))
    q=(W-1)/(W+1)
    p=2*q/(1+q*q)
    t=p*q
    den=1+(-t)**(N//2)
    even=(p+(-t)**(N//2)/p)/den
    odd=(-q-(-t)**(N//2)/q)/den
    D=(even-odd)/2
    def raw(j):
        return (-t)**(j//2)*((p-q)/2 if j%2 else 1)
    c=[(raw(d)+raw(N-d))/den for d in range(1,N)]
    assert 2*c[0]==even+odd
    w=gibbs(b)
    norm=sum(w)
    for k in range(5):
        u=sum(n*v for v,(h,n) in zip(w,observable))
        z=sum(h*v for v,(h,n) in zip(w,observable))
        # Coefficients of log(2) and log(3) in 4*(equilibrium - current energy) per bond.
        two=-4*F(u,N*norm*scale**k)+(3 if k==0 else 0)
        three=4*F(z,N*norm*scale**k)-(F(9,4) if k==0 else 0)
        corr=c[0]+3*D
        correction=sum((1-odd if i%2 else 2*(1+even))*(-2*(a+r)-F(lams[i],100))**k for i in spins)/3
        assert two==-corr
        assert three==F(3,4)*corr+(F(3**b,1+3**b)-F(3,4))*correction
        if k<4:
            w=apply(w)
            D*=-2*(a+r)
            c=[-2*r*v+2*a*sum(sign*c[j]-v for j in (i-1,i+1) if 0<=j<len(c)) for i,v in enumerate(c)]
    print('exchange',sign,'Gibbs b',b,'full energy Taylor orders 0..4 both log coefficients match')

if __name__=='__main__':
    assert __debug__ and size==32768
    for sign in (1,-1):
        apply=gen(sign)
        assert all(x==0 for x in apply(gibbs(1)))
        print('invariant law checked',size,sign)
        for b in (2,3):test(sign,b,apply)
        del apply
from fractions import Fraction as Q
from itertools import product
from math import isqrt, factorial

precision=10**32

class I:
    def __init__(self,l,h=None):
        if h is None:h=l
        assert type(l) in (Q,int) and type(h) in (Q,int) and h>=l
        self.l=Q((l*precision)//1,precision)
        self.h=-Q((-h*precision)//1,precision)
    @staticmethod
    def of(x):return x if isinstance(x,I) else I(x)
    def __add__(self,x):
        x=self.of(x)
        return I(self.l+x.l,self.h+x.h)
    __radd__=__add__
    def __neg__(self):return I(-self.h,-self.l)
    def __sub__(self,x):return self+(-self.of(x))
    def __rsub__(self,x):return -self+x
    def __mul__(self,x):
        x=self.of(x)
        vals=[a*b for a in (self.l,self.h) for b in (x.l,x.h)]
        return I(min(vals),max(vals))
    __rmul__=__mul__
    def rec(self):
        assert self.h<0 or self.l>0
        return I(1/self.h,1/self.l)
    def __truediv__(self,x):return self*self.of(x).rec()
    def __rtruediv__(self,x):return self.rec()*x
    def inside(self,a,b):
        assert a<self.l<=self.h<b, (self.l,self.h,a,b)
    def print_bounds(self,digits=9):
        # Integer endpoints in units 10^(-digits).
        den=10**digits
        return f'[{self.l*den//1},{-((-self.h*den)//1)}] / {den}'

def log_int(n):
    z=Q(n-1,n+1)
    a=2*sum(z**j/j for j in range(1,129,2))
    return I(a,a+2*z**129/(129*(1-z*z)))

def exp(x):
    assert -4<=x.l<=x.h<=4
    a=I(1)
    for j in range(68,0,-1):a=1+x*a/j
    rest=Q(4**69,factorial(69))/(1-Q(4,70))
    return a+I(-rest,rest)

L2,L3=log_int(2),log_int(3)
m=3*L3/4-L2
def W(b):
    return (exp(b*(L3-L2))+exp(-b*L2))/2
def R(q,low):
    lo=Q(low,10**10)
    hi=lo+Q(1,10**10)
    target=(1+q)/(1-q)
    assert 2<lo<hi<3 and W(lo).h<target.l<=target.h<W(hi).l
    y=exp(I(lo,hi)*L3)
    return (y/(1+y)-Q(3,4))*L3

def p(q):return 2*q/(1+q*q)
def edge(q,chi):
    v=p(q)*q
    return ((p(q)-q)/2-chi*v)/(1+v)
sd=isqrt(5*precision**2)
x=I(Q(1,8))
y=I(Q(sd,precision),Q(sd+1,precision))-2


def test_match():
    rx,ry=R(x,20937289496),R(y,27830366719)
    a,b=2*rx*(1+p(x)),rx*(1+x)
    c,d=2*ry*(1+p(y)),ry*(1+y)
    for z in (a,b,c,d): z.inside(0,1)
    det=a*d-b*c
    det.inside(Q(-7,1000),Q(-6,1000))
    print('label determinant',det.print_bounds())
    assert 2/Q(6,1000)<400
    assert edge(x,1).l>0 and edge(y,-1).l>2*edge(x,-1).h>0
    assert (y*y+4*y-1).l<=0<=(y*y+4*y-1).h
    print('ratio for slower minus', (edge(y,-1)/edge(x,-1)).print_bounds())
    gap=Q(1,10**18)
    eps=400*3*3**6*6*gap*10
    assert eps<Q(1,10**9)
    nodes=(Q(1,6),Q(1,4),Q(1,3))
    noise=I(-3*eps,3*eps)
    s,t,u=[sum(z**i for z in nodes)+noise for i in (1,2,3)]
    e2=(s*s-t)/2
    e3=(s*s*s-3*s*t+2*u)/6
    def poly(z):return ((z-s)*z+e2)*z-e3
    h=Q(1,1000)
    assert exp(I(-2)).h<nodes[0]-h and nodes[-1]+h<exp(I(-1)).l
    for i,z in enumerate(nodes):
        assert ((-1)**i*poly(z-h)).h<0<((-1)**i*poly(z+h)).l
    print('delta = 1e-18: 3 disjoint cubic brackets, nodes 1/6,1/4,1/3 +/- 0.001')
    print('uniform per-mean perturbation bound',eps)
    print('3 positive times, two temperatures, both alternatives: certified')
if __name__=='__main__':test_match()
