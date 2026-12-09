"""Hydrogenic Coulomb moments for general orbitals in a complex spherical basis."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import factorial,prod
from hydrogen_shell import (radial,multiply,norm,angular_norm,angular_product,
                            raw_direct)
from moments import add,clean,upper_tail,radial_integral,rational_integral,signed_permutations

cache=lru_cache(None)


@cache
def transition(a,i):
    return F(1,a[0])+F(1,i[0]),multiply(radial(*a[:2]),radial(*i[:2])),angular_product(a[1],a[2],i[1],i[2]),i[2]-a[2]


@cache
def angular_three(l,m,k,n,b,t):
    if m+n+t or abs(m)>l or abs(n)>k or abs(t)>b:
        return F(0)
    return angular_product(l,-m,k,n).get(b,0)*angular_norm(b,t)


@cache
def newton(pair):
    rate,rs,angular,m=transition(*pair)
    out={}
    for l,cf in angular.items():
        terms=defaultdict(F)
        for k,c in rs.items():
            t=cf*c/(2*l+1)
            tail=upper_tail(k+l+2,rate)
            terms[0,-l-1]+=t*tail[0]
            for j,w in tail.items():
                terms[rate,j-l-1]-=t*w
            for j,w in upper_tail(k+1-l,rate).items():
                terms[rate,j+l]+=t*w
        out[l,m]=clean(terms)
    return out


NUCLEAR=None


@cache
def one(p,degree):
    rate,rs,hs,m=transition(*p)
    if m or 0 not in hs:
        return F(0)
    return hs[0]*sum(c*factorial(2+j-degree)/rate**(3+j-degree) for j,c in rs.items())


@cache
def potential(p):
    return {(0,0):{(0,-1):F(1)}} if p is NUCLEAR else newton(p)


@cache
def shared(p,q,t):
    if q is not None and (t is None or q>t):
        return shared(p,t,q)
    rate,rs,hs,m=transition(*p)
    terms=defaultdict(F)
    for (k,n),a in potential(q).items():
        for (b,tt),c in potential(t).items():
            ang=sum(h*angular_three(l,m,k,n,b,tt) for l,h in hs.items())
            if ang:
                for j,v in rs.items():
                    for (ar,ap),w in a.items():
                        for (cr,cp),u in c.items():
                            terms[rate+ar+cr,2+j+ap+cp]+=ang*v*w*u
    return radial_integral(terms)


@cache
def transform(p,l):
    a,rs,_,_=transition(*p)
    out=defaultdict(F)
    for k,v in rs.items():
        assert k>=l
        coeff={(1,l+2):2*2**l*factorial(l+1)}
        for _ in range(k-l):
            tmp=defaultdict(F)
            for (i,d),b in coeff.items():
                if i:
                    tmp[i-1,d]-=i*b
                tmp[i+1,d+1]+=2*d*b
            coeff=tmp
        for (i,d),b in coeff.items():
            out[d]+=v*b*a**i
    return clean(out)


@cache
def squared(p,q):
    if p>q:
        return squared(q,p)
    a,_,hh,m=transition(*p)
    b,_,qq,n=transition(*q)
    out={}
    if m+n:
        return out
    for l in hh.keys()&qq.keys():
        ang=hh[l]*qq[l]*angular_norm(l,m)/2
        for i,c in transform(p,l).items():
            for j,v in transform(q,l).items():
                add(out,rational_integral(l,a*a,i,b*b,j),ang*c*v)
    return clean(out)


@cache
def jpair(p,q):
    return raw_direct((*p[0],1),(*q[0],1),(*p[1],1),(*q[1],1))


def overlap(p):
    return norm((*p[0],1)) if p[0]==p[1] else F(0)


@cache
def graph(p):
    n=len(p)
    wg,w2,mix,vs,v2=F(0),{}, {},F(0),F(0)
    for i in range(n):
        left=prod(overlap(p[h]) for h in range(n) if h!=i)
        if left:
            vs+=left*one(p[i],1)
            v2+=left*one(p[i],2)
    pairs=list(combinations(range(n),2))
    for i,j in pairs:
        left=prod(overlap(p[h]) for h in range(n) if h not in (i,j))
        if left:
            wg+=left*jpair(p[i],p[j])
            v2+=2*left*one(p[i],1)*one(p[j],1)
            add(w2,squared(p[i],p[j]),left)
            add(mix,shared(p[i],p[j],NUCLEAR),left)
            add(mix,shared(p[j],p[i],NUCLEAR),left)
        for k in range(n):
            if k not in (i,j):
                left=prod(overlap(p[h]) for h in range(n) if h not in (i,j,k))
                if left:
                    add(mix,{1:left*jpair(p[i],p[j])*one(p[k],1)})
    for e,f in combinations(pairs,2):
        both=set(e)&set(f)
        left=prod(overlap(p[h]) for h in range(n) if h not in e and h not in f)
        if not left:
            continue
        if both:
            i,=both
            j,k=sorted((set(e)|set(f))-both)
            add(w2,shared(p[i],p[j],p[k]),2*left)
        else:
            add(w2,{1:2*left*jpair(*(p[i] for i in e))*jpair(*(p[i] for i in f))})
    return wg,clean(w2),clean(mix),vs,v2


@cache
def det_moments(bra,ket):
    if bra>ket:
        return det_moments(ket,bra)
    wg,w2,mix,vs,v2=F(0),{}, {},F(0),F(0)
    for perm,sign in signed_permutations(len(bra)):
        if any(a[3]!=ket[k][3] for a,k in zip(bra,perm)):
            continue
        p=tuple(sorted((a[:3],ket[k][:3]) for a,k in zip(bra,perm)))
        w,b,c,v,d=graph(p)
        wg+=sign*w
        vs+=sign*v
        v2+=sign*d
        add(w2,b,sign)
        add(mix,c,sign)
    return wg,clean(w2),clean(mix),vs,v2
