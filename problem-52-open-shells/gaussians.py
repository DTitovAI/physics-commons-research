"""Variational upper certificates for the three-electron ion, using integer arithmetic."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from helium import atan_interval

DEN=100000
SCALE=10**28
u,v=atan_interval(F(1,5))
x,y=atan_interval(F(1,239))
PI=(16*u-4*y,16*v-4*x)


def matrix(p):
    a,b,c,d,e,f=p
    assert min(a,b,c)>0 and min(d,e,f)>=0
    return ((a+d+e,-d,-e),(-d,b+d+f,-f),(-e,-f,c+e+f))


def root(n,d):
    assert n>=0 and d>0
    return isqrt(SCALE**2*n//d)


@lru_cache(None)
def raw(para,parb,swapped):
    if para>parb:
        return raw(parb,para,swapped)
    a,b=matrix(para),matrix(parb)
    if swapped:
        b=tuple(tuple(b[i][j] for j in (2,1,0)) for i in (2,1,0))
    c=tuple(tuple(a[i][j]+b[i][j] for j in range(3)) for i in range(3))
    (h,k,l),(_,m,n),(_,_,o)=c
    adj=((m*o-n*n,l*n-k*o,k*n-m*l),(l*n-k*o,h*o-l*l,k*l-h*n),(k*n-m*l,k*l-h*n,h*m-k*k))
    det=h*adj[0][0]+k*adj[1][0]+l*adj[2][0]
    assert h>0 and h*m>k*k and det>0
    sn,sd=DEN**9,det**3
    ss=root(sn,sd)
    kt=3*sum(a[i][j]*adj[j][s]*b[s][i] for i in range(3) for j in range(3) for s in range(3))
    kd=2*det*DEN
    assert kt>0
    kk=root(sn*kt**2,sd*kd**2)
    def moment(w):
        assert w>0
        lo,hi=PI
        nn,dd=2*DEN**8,det**2*w
        return (root(nn*hi.denominator,dd*hi.numerator),
                1+root(nn*lo.denominator,dd*lo.numerator))
    def total(ws):
        vals=[moment(t) for t in ws]
        return tuple(map(sum,zip(*vals)))
    vs=total([adj[i][i] for i in range(3)])
    ws=total([adj[i][i]+adj[j][j]-2*adj[i][j] for i,j in ((0,1),(0,2),(1,2))])
    return ((ss,ss+1),(kk,kk+1),vs,ws)


def upper(z,case):
    p=list(map(tuple,case["parameters"]))
    cc=case["coefficients"]
    assert len(p)==len(cc)>0 and len(set(p))==len(p) and all(type(c)==int for c in cc)
    lower=[0]*4
    upper=[0]*4
    for i,a in enumerate(p):
        for j in range(i+1):
            coeff=cc[i]*cc[j]*(1 if i==j else 2)
            direct,exchange=(raw(a,p[j],t) for t in (False,True))
            for k,((ld,ud),(le,ue)) in enumerate(zip(direct,exchange)):
                left,right=coeff*(ld-ue),coeff*(ud-le)
                lower[k]+=min(left,right)
                upper[k]+=max(left,right)
    assert lower[0]>0
    num=z*z*(upper[1]-lower[2])+z*upper[3]
    assert num<0
    return F(num,upper[0])
