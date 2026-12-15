"""Independent multipole route using coupled harmonics and r=s+t.
This file can replace integrals.py in the certificate check.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial as fac,comb,isqrt,prod
from itertools import combinations
cache=lru_cache(None)

@cache
def poly(n,l):
    d=n-l-1
    alpha=2*l+1
    out=[F(1)]
    for j in range(d):
        out.append(out[-1]*F(-2*(d-j),n*(alpha+j+1)*(j+1)))
    return out

@cache
def product(a,b):
    A=poly(*a)
    B=poly(*b)
    out=[F(0)]*(len(A)+len(B)-1)
    for i,x in enumerate(A):
        for j,y in enumerate(B):out[i+j]+=x*y
    return tuple(enumerate(out,2+a[1]+b[1]))

@cache
def cone(rate,other,u,v):
    # outer r=s+t, inner s
    return sum(comb(u,j)*fac(j)*fac(u+v-j)/rate**(j+1)/(rate+other)**(u+v-j+1)
               for j in range(u+1))

@cache
def R(ab,cd,k):
    rate=sum(F(1,o[0]) for o in ab)
    other=sum(F(1,o[0]) for o in cd)
    return sum(x*y*(cone(rate,other,u-1-k,v+k)+cone(other,rate,v-1-k,u+k))
               for u,x in product(*ab) for v,y in product(*cd))

@cache
def ang(l,m):
    return F(fac(l+abs(m)),(2*l+1)*fac(l-abs(m)))

@cache
def norm(o):
    n,l,m,_=o
    return ang(l,m)*sum(x*fac(j)*F(n,2)**(j+1) for j,x in product((n,l),(n,l)))

@cache
def unit(l,m,h,p,k):
    # <h,p|sqrt(4*pi/(2k+1))*Y(k,p-m)|l,m> with squared angular norms
    # absorbed, returning sign and square
    from check import orbital
    a,x=orbital(l,0,k,0,h)
    b,y=orbital(l,m,k,p-m,h)
    s=-1 if (min(m,0)+min(p,0))%2 else 1
    return a*b*s,x*y*F(2*l+1,2*h+1)*ang(l,m)*ang(h,p)

@cache
def direct(a,b,i,j):
    if a[3]!=i[3] or b[3]!=j[3] or a[2]+b[2]!=i[2]+j[2]:return F()
    ll=max(abs(a[1]-i[1]),abs(b[1]-j[1]),abs(i[2]-a[2]))
    hh=min(a[1]+i[1],b[1]+j[1])
    total=F()
    for k in range(ll,hh+1):
        if (a[1]+i[1]+k)%2 or (b[1]+j[1]+k)%2:continue
        s,u=unit(a[1],a[2],i[1],i[2],k)
        t,v=unit(j[1],j[2],b[1],b[2],k)
        if u*v==0:continue
        f=u*v
        z=F(isqrt(f.numerator),isqrt(f.denominator))
        assert z*z==f
        total+=s*t*z*R(tuple(sorted((a[:2],i[:2]))),tuple(sorted((b[:2],j[:2]))),k)
    return total

def raw_pair(a,b,i,j):return direct(a,b,i,j)-direct(a,b,j,i)

class Shell:
    def __init__(self,n):
        levels={q:[(q,l,m,t) for l in range(q) for m in range(-l,l+1) for t in (1,-1)]
                for q in range(1,n+1)}
        self.orbs=levels[n]
        def diag(i,j):
            return raw_pair(i,j,i,j)/(norm(i)*norm(j))
        self.core_field=[sum((diag(i,j) for q in range(1,n) for j in levels[q]),F())
                          for i in self.orbs]
        self.diag={(i,j):diag(self.orbs[i],self.orbs[j]) for i,j in combinations(range(len(self.orbs)),2)}

if __name__=='__main__':
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    import check
    check.main()
