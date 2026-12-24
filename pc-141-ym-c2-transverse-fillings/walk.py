"""Exact SU(2) coefficient tests. Compare path differences to ordered holonomy."""
from fractions import Fraction as F
from itertools import product,combinations
from math import comb
from random import Random
import json
one=(1,0,0,0)
zero=(0,0,0,0)
def add(x,y):return tuple(i+j for i,j in zip(x,y))
def scale(q,s):return tuple(v*s for v in q)
def star(q):return (q[0],-q[1],-q[2],-q[3])
def mul(p,q):
    a,b,c,d=p
    w,x,y,z=q
    return (a*w-b*x-c*y-d*z,a*x+b*w+c*z-d*y,a*y-b*z+c*w+d*x,a*z+b*y-c*x+d*w)
def dot(x,y):return sum(i*j for i,j in zip(x,y))
def shift(p,i):return p[:i]+(p[i]+1,)+p[i+1:]
def jet(q,x):
    # k-th derivatives at zero of exp(t*x)*q, without factorials.
    a=[q]
    for j in range(4):a.append(mul(x,a[-1]))
    return a
def times(a,b):
    c=[]
    for n in range(5):
        t=zero
        for k in range(n+1):t=add(t,scale(mul(a[k],b[n-k]),comb(n,k)))
        c.append(t)
    return c
def test(d,q,seed):
    rng=Random(seed)
    data={}
    raw={}
    for p in product(range(d+1),repeat=3):
        for i in range(3):
            if p[i]==d:continue
            frozen=any(p[j] in (0,d) for j in range(3) if j!=i) or (i==2 and p[2]<d-1)
            x=zero if frozen else (0,)+tuple(rng.randint(-3,3) for _ in range(3))
            u=one
            if i==1:
                for k in range(p[0]):u=mul(q,u)
            raw[p,i]=x
            data[p,i]=jet(u,x)
    energy=[F(0)]*5
    rot2=F(0)
    faces=0
    for p in product(range(d+1),repeat=3):
        for i,j in combinations(range(3),2):
            if max(p[i],p[j])==d:continue
            w=F(1,2) if p[3-i-j] in (0,d) else F(1)
            edges=[(p,i),(shift(p,i),j),(shift(p,j),i),(p,j)]
            a,b,c,e=(data[k] for k in edges)
            f,g=times(a,b),times(e,c)
            diff=[add(l,scale(r,-1)) for l,r in zip(f,g)]
            u=times(times(f,list(map(star,c))),list(map(star,e)))
            rot=zero
            for k,s in zip(edges,(1,1,-1,-1)):
                rot=add(rot,scale(raw[k],s))
            rot2+=w*dot(rot,rot)
            for n in range(5):
                sq=sum(comb(n,k)*dot(diff[k],diff[n-k]) for k in range(n+1))
                value=(n==0)-u[n][0]
                assert sq==2*value
                energy[n]+=w*value
            faces+=1
    # The constant commuting flux is stationary for pinned variations.
    # Minimality for a nonzero flux is not assumed by this diagnostic.
    assert energy[1]==0 and rot2>0
    if q==one:assert energy[0]==0 and energy[2]==rot2
    return faces,energy[3]!=0
values=[test(d,q,d+4) for d in (2,3,4,5)
        for q in (one,(F(60,61),F(11,61),0,0))]
assert any(v for n,v in values)
print(json.dumps(dict(cells=len(values),plaquettes=sum(n for n,v in values),
   nonzero_cubic=sum(v for n,v in values),highest_derivative=4),sort_keys=True))
