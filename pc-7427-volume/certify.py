"""Finite-power bounds. Fixed rational witnesses, integer outward enclosures throughout."""
from fractions import Fraction as Q
from math import factorial, isqrt
from functools import lru_cache
from pathlib import Path
import json

assert __debug__
U=10**25
def ceildiv(a,b):return -((-a)//b)
def up(x):return ceildiv(U*x.numerator,x.denominator)
def root(x):
    assert x>=0
    return isqrt(x*U)+1
def mul(a,b):
    assert min(a,b)>=0
    return ceildiv(a*b,U)
def show(a):return f'{a//U}.{a%U:025}'
def mom(k):return Q(factorial(k+1)*(k*k+k+2),2)
@lru_cache(None)
def constants(T,r):
    assert 0<T<r
    expo=1/sum(Q(T,2)**i/factorial(i) for i in range(96))
    m=min(sum(mom(j)/r**(j+1) for j in range(k+1))
          +mom(k+1)/(r**(k+1)*(r-T)) for k in range(17))
    return expo,m
def dual(vv,orth,dec,w):
    k,T,r=w
    mu=Q(k,100)
    assert mu>0 and vv>0 and orth>=0
    a=vv/(4*mu)-2*mu
    l=Q(up(a)+root(up(a*a+3*orth)),2*U)
    assert l>0 and l*(l-a)>=3*orth/4
    n2=2*vv+4*orth+32*mu**2-dec
    assert n2>0
    e,h=constants(T,r)
    return up(mu),up(r*l),up(l*e),up(h*n2/(4*l))
def dot(c,X,S,T):
    a,b,d,f=c
    return mul(a,S)+mul(b,X)+mul(d,T)+f
def enclose(caseidx,n=1024,verbose=True):
    p0,v0,loss,goal=CASES[caseidx]
    p=Q(p0,1000);v=Q(1,v0)
    alpha=Q(loss,20)
    h0=p*p+(p+v)/3+2*p*v+v*v
    y=g=j=0
    maxattempt=0
    for i in range(1,n+1):
        l=Q((i-1)**2,n*n);r=Q(i*i,n*n)
        w=next(a for a in grids[caseidx] if n*a[0]>=512*i)
        m0=p+v*l;m1=p+v*r
        fac=1-2*alpha*r/3
        m=m0*fac
        f=Q(0) if loss else (p/m1)**3
        vbound=dual(Q(1),Q(0),4*f/3,w[1])
        kbound=dual(1/(5*fac),4/(45*fac),8*f/315,w[2])
        xbound=dual(p/m,v*r/m,4*f/3,w[3])
        g0=up(2/fac**2-2+8*alpha*r*h0/m0)
        coef=up(2*m1*m1*(r-l))
        im=up(1/m);im2=up(1/m**2)
        # g bounds G-2 M^2, and can be replaced by a positive upper bound.
        Y,G=y,g
        for a in range(45):
            X=mul(Y,im)
            S=g0+mul(G,im2)+4*X
            T=root(6*(S+4*root(2*X)))
            ny=y+mul(coef,dot(vbound,X,S,T))
            ng=g+2*mul(coef,dot(kbound,X,S,T))
            if ny<Y and ng<G:
                j+=up(v*(r-l))+mul(coef,dot(xbound,X,S,T))
                y,g=ny,ng
                maxattempt=max(maxattempt,a+1)
                break
            Y=max(Y,ny+10**6)
            G=max(G,ng+10**6)
        else:raise ArithmeticError(i)
    J=Q(j,U);M=p+v
    gain=Q(round(10**6*(p+M-J)/(2*(M+v))),10**6)
    assert 0<gain<1
    d=gain*J+(1-gain)*(p-gain*M)+gain*gain*v
    d+=2*alpha*(1-gain)*max(Q(0),gain*h0-97*p/300)
    eta=sum((-2*alpha/3)**k/factorial(k) for k in range(10))
    assert d>0 and eta>0
    if verbose:
        print('p',p,'noise',v,'loss through',alpha,'slabs',n,'box iterations at most',maxattempt)
        print('y <=',show(y),'G-2M^2 <=',show(g))
        print('j <=',show(j),'gain',gain,'distortion <=',show(up(d)))
        print('rate strictly above',goal,'/100 bits')
    assert (p*eta/Q(up(d),U))**100 > 2**goal
    return J,gain,Q(up(d),U),p*eta/Q(up(d),U)
CASES=[(64,1000,0,458),(36,10000,0,697),(50,1000,1,409),(25,10000,1,633)]
grids=json.loads(Path(__file__).with_name('witness.json').read_text())
if __name__=='__main__':
    for idx in range(4):enclose(idx)
