"""Exact contractions of W-delta*V against two, three or four occupied orbitals."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import prod
from coulomb import overlap,one,jpair,norm,add,clean,signed_permutations
from core_channels import PLAIN,coupled_inner,factor

cache=lru_cache(None)


@cache
def two(s,t,det,delta):
    out=defaultdict(F)
    for perm,sgn in signed_permutations(4):
        a,b,c,d=(det[i] for i in perm)
        if s[3]!=a[3] or t[3]!=b[3]:
            continue
        p,q=(s[:3],a[:3]),(t[:3],b[:3])
        op,oq=overlap(p),overlap(q)
        oc,od=(c,PLAIN),(d,PLAIN)
        cn=sgn*op*oq
        if cn:
            out[1,oc,od]+=cn
            out[0,(c,None),od]-=delta*cn
            out[0,oc,(d,None)]-=delta*cn
        out[0,oc,od]+=sgn*(jpair(p,q)-delta*(op*one(q,1)+oq*one(p,1)))
        if oq:
            out[0,(c,p),od]+=sgn*oq
            out[0,oc,(d,p)]+=sgn*oq
        if op:
            out[0,(c,q),od]+=sgn*op
            out[0,oc,(d,q)]+=sgn*op
    return clean(out)


@cache
def three(s,t,u,det,delta):
    out=defaultdict(F)
    for (power,a,b),c in two(s,t,det,delta).items():
        if a[0][3]!=u[3]:
            continue
        if power:
            out[b[0],(u[:3],a[0][:3])]+=c
        else:
            v=factor((u,PLAIN),a)
            assert v.keys()<={1}
            out[b]+=c*v.get(1,0)
    return clean(out)


@cache
def four(out,det,delta):
    s,t,u,v=out
    return sum((c*factor((v,PLAIN),key).get(1,0) for key,c in three(s,t,u,det,delta).items()),F(0))


@cache
def tables(out,d):
    if len(out)==2:
        w=two(*out,d,0)
        m=two(*out,d,1)
    elif len(out)==3:
        w=three(*out,d,0)
        m=three(*out,d,1)
    else:
        raise ValueError("Source size")
    v=dict(w)
    add(v,m,-1)
    return w,clean(v)


@cache
def pieces(out,b,k):
    n=prod(norm(s) for s in out)
    val=[{} for _ in range(3)]
    if len(out)==4:
        wb,wk=four(out,b,0),four(out,k,0)
        vb,vk=wb-four(out,b,1),wk-four(out,k,1)
        return [{1:c/n} for c in (wb*wk,-vb*wk-wb*vk,vb*vk)]
    a,bn=tables(out,b)
    c,d=tables(out,k)
    for i,(u,v) in enumerate(((a,c),(bn,c),(a,d),(bn,d))):
        direction=1 if i in (0,3) else -1
        index=(0,1,1,2)[i]
        for p,s in u.items():
            for q,t in v.items():
                if len(out)==2:
                    eig=coupled_inner(p,q)
                    scale=direction*s*t/(2*n)
                else:
                    eig=factor(p,q)
                    scale=direction*s*t/n
                add(val[index],eig,scale)
    return tuple(clean(v) for v in val)
