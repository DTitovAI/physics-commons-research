"""Finite positive improvements to the resolvent bound on a hydrogenic continuum channel."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from core_channels import PLAIN
from coulomb import (angular_norm,angular_product,potential,radial,radial_integral,
                     multiply,norm,add,clean)
from spectators import three

cache=lru_cache(None)
# Each (rate, additional powers of r beyond l) defines one radial test function.
TESTS=tuple((F(a,b),j) for a,b in ((1,4),(1,2),(1,1),(2,1),(4,1),(8,1)) for j in (0,1))


def inner_radial(rate,rs):
    return sum(c*factorial(k+2)/rate**(k+3) for k,c in rs.items())


def diff(l,rate,rs,gamma):
    out=defaultdict(F)
    for m,c in rs.items():
        out[m-2]+=c*F(l*(l+1)-m*(m+1),2)
        out[m-1]+=c*(rate*(m+1)-1)
        out[m]-=c*(rate**2/2+gamma)
    return clean(out)


@cache
def overlap_n(t,l,bi,ji,n):
    return inner_radial(bi+F(1,n),multiply({l+ji:F(1)},radial(n,l)))


@cache
def hankel(t,l):
    gamma=-F(1,2*(t+1)**2)
    h0,h1=[],[]
    for bi,ji in TESTS:
        r1,r0=[],[]
        ui={l+ji:F(1)}
        di=diff(l,bi,ui,gamma)
        for bj,jj in TESTS:
            uj={l+jj:F(1)}
            dj=diff(l,bj,uj,gamma)
            w=inner_radial(bi+bj,multiply(di,dj))
            v=inner_radial(bi+bj,multiply(ui,dj))
            for n in range(l+1,t+1):
                e=-F(1,2*n*n)-gamma
                z=overlap_n(t,l,bi,ji,n)*overlap_n(t,l,bj,jj,n)
                z/=inner_radial(F(2,n),multiply(radial(n,l),radial(n,l)))
                w-=e*e*z
                v-=e*z
            r0.append(w);r1.append(v)
        h0.append(r0);h1.append(r1)
    return h0,h1


@cache
def one_integral(l,m,beta,poly,x):
    orb,p=x
    a,ell,mm,_=orb
    angle=angular_product(l,m,ell,mm)
    coeff=multiply(dict(poly),radial(a,ell))
    rate=beta+F(1,a)
    if p==PLAIN:
        return (inner_radial(rate,coeff)*angle.get(0,0)) if m==mm else F(0)
    ans=defaultdict(F)
    for (n,phase),po in potential(p).items():
        if phase!=m-mm or n not in angle:
            continue
        c=angle[n]*angular_norm(n,phase)
        for j,v in coeff.items():
            for (bk,k),h in po.items():
                ans[rate+bk,2+j+k]+=c*v*h
    val=radial_integral(ans)
    assert val.keys()<={1}
    return val.get(1,F(0))


@cache
def radial_key(t,l,m,spin,bi,ji,x):
    if x[0][3]!=spin:
        return F(0)
    gamma=-F(1,2*(t+1)**2)
    dr=diff(l,bi,{l+ji:F(1)},gamma)
    w=one_integral(l,m,bi,tuple(sorted(dr.items())),x)
    for n in range(l+1,t+1):
        delta=-F(1,2*n*n)-gamma
        normrad=inner_radial(F(2,n),multiply(radial(n,l),radial(n,l)))
        p=tuple(sorted(radial(n,l).items()))
        w-=delta*overlap_n(t,l,bi,ji,n)*one_integral(l,m,F(1,n),p,x)/normrad
    return w


def sources(t,l,m,spin,src,det):
    ww=three(*src,det,0)
    vv=dict(ww)
    add(vv,three(*src,det,1),-1)
    return [[sum((c*radial_key(t,l,m,spin,bi,j,x) for x,c in vec.items()),F(0))
             for bi,j in TESTS] for vec in (ww,clean(vv))]
