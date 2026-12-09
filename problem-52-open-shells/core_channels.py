"""Contract the four-electron multiplication operator on a filled 1s core."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from coulomb import (one,jpair,shared,squared,overlap,norm,add,clean)

cache=lru_cache(None)
CORE=(1,0,0)
CN=norm((*CORE,1))
PLAIN=()


def conjugate(p):
    return p[::-1] if p else p


@cache
def factor(x,y):
    a,p=x
    b,q=y
    if a[3]!=b[3]:
        return {}
    tr=a[:3],b[:3]
    if p!=PLAIN and q!=PLAIN:
        return shared(tr,conjugate(p),q)
    pot=conjugate(p) if q==PLAIN else q
    if pot==PLAIN:
        return {1:overlap(tr)}
    return {1:(one(tr,1) if pot is None else jpair(tr,pot))}


@cache
def coupled_inner(x,y):
    px,ax,bx=x
    py,ay,by=y
    if ax[0][3]!=ay[0][3] or bx[0][3]!=by[0][3]:
        return {}
    kernel=px+py
    if not kernel:
        u,v=factor(ax,ay),factor(bx,by)
        # Each uncontracted side carries at most one nontrivial potential.
        if u.keys()<={1}:
            return {k:c*u.get(1,0) for k,c in v.items()}
        assert v.keys()<={1}
        return {k:c*v.get(1,0) for k,c in u.items()}
    a=(ax[0][:3],ay[0][:3])
    b=(bx[0][:3],by[0][:3])
    if kernel==2:
        return squared(a,b)
    first=[v for v in (conjugate(ax[1]),ay[1]) if v!=PLAIN]
    second=[v for v in (conjugate(bx[1]),by[1]) if v!=PLAIN]
    if first:
        assert not second and len(first)==1
        return shared(a,b,first[0])
    if second:
        assert len(second)==1
        return shared(b,a,second[0])
    return {1:jpair(a,b)}


@cache
def valence(i,j,delta):
    """Unnormalized antisymmetric tensor before the factor 1/sqrt(2)."""
    result=defaultdict(F)
    for a,b,sgn in ((i,j,1),(j,i,-1)):
        aa,bb=(a,PLAIN),(b,PLAIN)
        result[1,aa,bb]+=sgn
        result[0,aa,bb]+=sgn*(F(5,8)-2*delta)
        def screened(x):
            return (((x,(CORE,CORE)),2/CN),(((*CORE,x[3]),(CORE,x[:3])),-1/CN),
                    ((x,None),-delta))
        for new,c in screened(a):
            result[0,new,bb]+=sgn*c
        for new,c in screened(b):
            result[0,aa,new]+=sgn*c
    return clean(result)


@cache
def contract(s,i,j,delta):
    """Coefficient vector after annihilating one normalized-orbital source s (before normalization)."""
    ans=defaultdict(F)
    for (power,a,b),c in valence(i,j,delta).items():
        if s[3]!=a[0][3]:
            continue
        if power:
            assert a[1]==b[1]==PLAIN
            ans[b[0],(s[:3],a[0][:3])]+=c
        else:
            v=factor((s,PLAIN),a)
            assert v.keys()<={1}
            ans[b]+=c*v.get(1,0)
    return clean(ans)


@cache
def external_dot(s,i,j,k,l,delta):
    v=contract(s,i,j,delta)
    w=contract(s,k,l,delta)
    out={}
    for a,ca in v.items():
        for b,cb in w.items():
            add(out,factor(a,b),ca*cb)
    return out


def twice(s,t,i,j,delta):
    v=contract(s,i,j,delta)
    return sum(c*factor((t,PLAIN),x).get(1,0) for x,c in v.items())


@cache
def shell_channel(bra,ket,delta,level):
    i,j=bra[2:]
    k,l=ket[2:]
    weighted={}
    for s in level:
        value=dict(external_dot(s,i,j,k,l,delta))
        for t in bra[:2]:
            add(value,{1:-twice(s,t,i,j,delta)*twice(s,t,k,l,delta)/CN})
        add(weighted,value,1/norm(s))
    return clean({key:c*CN**2 for key,c in weighted.items()})


def channels(bra,ket,delta,second):
    """Full-core projection and weighted .number of n=2 orbitals on it.

    The two remaining coordinates are projected off both occupied core spin orbitals.
    """
    i,j=bra[2:]
    k,l=ket[2:]
    core=bra[:2]
    ans={}
    for x,a in valence(i,j,delta).items():
        for y,b in valence(k,l,delta).items():
            add(ans,coupled_inner(x,y),a*b/2)
    for s in core:
        add(ans,external_dot(s,i,j,k,l,delta),-1/CN)
    both=twice(*core,i,j,delta)*twice(*core,k,l,delta)/CN**2
    add(ans,{1:both})
    return clean({t:b*CN**2 for t,b in ans.items()}),shell_channel(bra,ket,delta,second)
