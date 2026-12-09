"""Positive two-electron continuum correction from finite, hydrogen-orthogonal radial tests."""
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations, product
from collections import defaultdict
from math import isqrt
from continuum import inner_radial, diff
from coulomb import angular_product, angular_norm, radial, multiply, clean
from hydrogen_shell import orbitals, norm
from pair_floor import triangle_integral

cache=lru_cache(None)

def unit_scale(val):
    assert val>0
    return F(max(1,isqrt(val.numerator*10**32//val.denominator)),10**16)

@cache
def tests(p,l,rate,count):
    """A nullspace of all protected hydrogenic orbitals, made before applying D."""
    levels=range(l+1,p+1)
    size=len(levels)+count
    rows=[[inner_radial(rate+F(1,n),multiply({l+j:F(1)},radial(n,l)))
           for j in range(size)] for n in levels]
    piv=[]
    for j in range(size):
        i=len(piv)
        hit=next((h for h in range(i,len(rows)) if rows[h][j]),None)
        if hit is None: continue
        rows[i],rows[hit]=rows[hit],rows[i]
        div=rows[i][j]
        rows[i]=[v/div for v in rows[i]]
        for h in range(len(rows)):
            if h!=i and rows[h][j]:
                v=rows[h][j]
                rows[h]=[x-v*y for x,y in zip(rows[h],rows[i])]
        piv.append(j)
    out=[]
    for j in range(size):
        if j in piv: continue
        u={l+j:F(1),**{l+col:-rows[i][j] for i,col in enumerate(piv)}}
        u=clean(u)
        scale=unit_scale(inner_radial(2*rate,multiply(u,u)))
        u={x:y/scale for x,y in u.items()}
        assert all(not inner_radial(rate+F(1,n),multiply(u,radial(n,l))) for n in levels)
        out.append((rate,tuple(sorted(u.items()))))
    return tuple(out)

@cache
def derivative(l,key,cut):
    b,p=key
    v=diff(l,b,dict(p),-F(1,2*(cut+1)**2))
    return b,tuple(sorted(v.items()))

@cache
def oneforms(l,m,cut,basis):
    di=[derivative(l,key,cut) for key in basis]
    def values(a,b):
        return [[angular_norm(l,m)*inner_radial(u[0]+v[0],multiply(dict(u[1]),dict(v[1])))
                 for v in b] for u in a]
    return values(basis,basis),values(basis,di),values(di,di)

@cache
def rints(ell,x,orb,y,orb2):
    b,p=x
    c,q=y
    n,l=orb
    nn,ll=orb2
    a=b+F(1,n)
    e=c+F(1,nn)
    p=multiply(dict(p),radial(n,l))
    q=multiply(dict(q),radial(nn,ll))
    return sum(pj*qk*(triangle_integral(a,1+j-ell,e,2+k+ell)+
                      triangle_integral(e,1+k-ell,a,2+j+ell)) for j,pj in p.items() for k,qk in q.items())

@cache
def direct(oa,x,i,ob,y,j):
    la,ma,sa=oa
    lb,mb,sb=ob
    if sa!=i[3] or sb!=j[3] or ma+mb!=i[2]+j[2]: return F(0)
    A=angular_product(la,ma,i[1],i[2])
    B=angular_product(lb,mb,j[1],j[2])
    m=ma-i[2]
    return sum((A[l]*B[l]*angular_norm(l,m)*rints(l,x,i[:2],y,j[:2])/(2*l+1)
               for l in A.keys()&B.keys()),F(0))

def pair_sources(st,r,params):
    largest=max(s[0] for d in st for s in d)
    lmax=params['lmax']
    rates=tuple(map(F,params['rates']))
    power=params.get('count',1)
    obs=tuple((l,m,s) for l in range(lmax+1) for m in range(-l,l+1) for s in (1,-1))
    internal=orbitals(1)+orbitals(2)
    out=[]
    for src in combinations(internal,2):
        rem=[]
        for d in st:
            if not set(src)<=set(d):
                rem.append(None)
            else:
                ij=[i for i,u in enumerate(d) if u not in src]
                order=[d.index(s) for s in src]+ij
                flips=sum(order[i]>order[j] for i,j in combinations(range(4),2))
                rem.append((d[ij[0]],d[ij[1]],(-1)**flips*norm(src[0])*norm(src[1])))
        if not any(rem): continue
        cut=r if all(u[0]==1 for u in src) else 2
        p=max(cut,largest)
        for oa,ob in product(obs,repeat=2):
            if (oa[1]+ob[1]+sum(u[2] for u in src) or oa[2]+ob[2]+sum(u[3] for u in src)
                    or (oa[0]+ob[0]+sum(u[1] for u in src)-sum(u[1] for u in st[0]))%2): continue
            la,lb=oa[0],ob[0]
            A=sum((tests(p,la,b,power) for b in rates),())
            B=sum((tests(p,lb,b,power) for b in rates),())
            da=[derivative(la,x,cut) for x in A]
            db=[derivative(lb,y,cut) for y in B]
            ix=list(product(range(len(A)),range(len(B))))
            def source(pair,i,j):
                if pair is None: return F(0)
                v,w,c=pair
                return c*(direct(oa,da[i],v,ob,B[j],w)+direct(oa,A[i],v,ob,db[j],w)
                          -direct(oa,da[i],w,ob,B[j],v)-direct(oa,A[i],w,ob,db[j],v))
            cols=[[source(pair,i,j) for i,j in ix] for pair in rem]
            if not any(any(col) for col in cols): continue
            sa,ha,qa=oneforms(la,oa[1],cut,A)
            sb,hb,qb=oneforms(lb,ob[1],cut,B)
            g0=[[qa[i][k]*sb[j][l]+2*ha[i][k]*hb[j][l]+sa[i][k]*qb[j][l]
                 for k,l in ix] for i,j in ix]
            g1=[[ha[i][k]*sb[j][l]+sa[i][k]*hb[j][l] for k,l in ix] for i,j in ix]
            out.append((src,cut,g0,g1,cols))
    return out
