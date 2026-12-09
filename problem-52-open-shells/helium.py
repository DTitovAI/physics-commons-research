"""A two-electron Temple bound in Hylleraas coordinates, with exact moments."""
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
from math import factorial
from moments import add,clean
from verify import log_series

cache=lru_cache(None)
S,T,U=(1,0,0),(0,1,0),(0,0,1)
WEDGE={(2,0,1):1,(0,2,1):-1}
ST={(2,0,0):1,(0,2,0):-1}


def multiply(p,q):
    out=defaultdict(F)
    for a,c in p.items():
        for b,v in q.items():
            out[tuple(i+j for i,j in zip(a,b))]+=c*v
    return clean(out)


def derivative(p,i):
    v={}
    for powers,c in p.items():
        d=powers[i]
        if d:
            reduced=list(powers)
            reduced[i]-=1
            v[tuple(reduced)]=d*c
    return v


def action(p):
    """Numerator of Z(H0+1)+1/u on exp(-s)p, separated into Z and constant."""
    ps,pt,pu=(derivative(p,i) for i in range(3))
    piece={}
    for i,d in enumerate((ps,pt,pu)):
        add(piece,derivative(d,i),-1)
    add(piece,ps,2)
    out=multiply(piece,WEDGE)
    add(out,multiply({(1,0,1):-4},ps))
    add(out,multiply({(0,1,1):4},pt))
    add(out,multiply(ST,pu),-2)
    piece=dict(pu)
    add(piece,derivative(pu,0),-1)
    add(out,multiply({(1,0,2):2,(1,2,0):-2},piece))
    add(out,multiply({(2,1,0):-2,(0,1,2):2},derivative(pu,1)))
    return clean(out),multiply(ST,p)


@cache
def wedge_moment(a,b,c):
    d=a+b+c
    return F(factorial(d+2),2**(d+3)*(b+1)*(b+c+2))


def integral(p):
    return sum((v*wedge_moment(*k) for k,v in p.items()),F(0))


@cache
def singular_moment(a,b,c):
    """A triple (constant, log(2) coefficient, pi^2/8 coefficient)."""
    assert b%2==0
    i=b//2
    d=a+b+c
    assert d>0
    radial=F(factorial(d-1),2**d)
    if c==0:
        return -radial*sum((F(1,(2*j+1)**2) for j in range(i)),F(0)), F(0), radial
    if c%2==0:
        return (radial/c*sum((F(1,b+1+2*j) for j in range(c//2)),F(0)),F(0),F(0))
    m=c//2
    constant=sum((F(1,2*j) for j in range(1,i+m+1)),F(0))-sum(
        (F(1,2*j+1) for j in range(i)),F(0))
    return radial*constant/c,radial/c,F(0)


def singular(p):
    result=[F(0)]*3
    for k,v in p.items():
        for i,c in enumerate(singular_moment(*k)):
            result[i]+=v*c
    return result


def atan_interval(x):
    n=29
    value=sum(((-1)**k*x**(2*k+1)/(2*k+1) for k in range(n)),F(0))
    alt=value+(-1)**n*x**(2*n+1)/(2*n+1)
    return min(value,alt),max(value,alt)


@cache
def constants():
    a,b=atan_interval(F(1,5))
    c,d=atan_interval(F(1,239))
    pi=(16*a-4*d,16*b-4*c)
    return ((F(1),F(1)),log_series(F(2)),(pi[0]**2/8,pi[1]**2/8))


def upper(expr):
    return sum(c*(u if c>=0 else l) for c,(l,u) in zip(expr,constants()))


def terms(degree):
    return [(a,b,c) for a in range(degree+1) for b in range(0,degree+1-a,2)
            for c in range(degree+1-a-b)]


def trial_lower(z,p):
    a,w=action(p)
    h=dict(w)
    add(h,a,z)
    norm=integral(multiply(multiply(p,p),WEDGE))
    assert norm>0
    mu=integral(multiply(p,h))/norm
    residual=dict(h)
    add(residual,multiply(WEDGE,p),-mu)
    variance=upper(singular(multiply(residual,residual)))/norm
    # Min-max gives lambda_2 of F_Z >= 3Z/8 from the nonnegative repulsion.
    gap=F(3*z,8)-mu
    assert gap>0 and variance>=0
    return mu-variance/gap
