"""Exact Slater integrals and fixed-projection many-electron Hamiltonians.

The spin-orbital tuple (principal n, orbital l, magnetic m, spin +/-1)
represents r^l L_{n-l-1}^{2l+1}(2r/n) exp(-r/n) times
P_l^{|m|}(cos theta) exp(i m phi)/sqrt(4 pi). Normalization is applied
in the determinant matrix. The filled-core constant may be omitted in
second differences at fixed principal shell.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, isqrt

from pair_floor import triangle_integral

cache = lru_cache(None)
BITS = 36
GRID = 2**BITS


def multiply(a,b):
    out = defaultdict(F)
    for i,c in a.items():
        for j,v in b.items():
            out[i+j] += c*v
    return {i:c for i,c in out.items() if c}


@cache
def associated(ell,k):
    """P_l^k(u) without (1-u^2)^(k/2), Condon--Shortley sign."""
    ans = {}
    for j in range((ell-k)//2+1):
        degree = ell-2*j
        ans[degree-k] = F((-1)**(j+k)*factorial(2*ell-2*j),
                            2**ell*factorial(j)*factorial(ell-j)*factorial(degree-k))
    return ans


@cache
def angular_product(la,ma,li,mi):
    """Coefficients of T_{L,mi-ma} in the product of conjugate(a) and i."""
    M = abs(mi-ma)
    extra = (abs(ma)+abs(mi)-M)//2
    assert 2*extra+M == abs(ma)+abs(mi)
    poly = multiply(associated(la,abs(ma)),associated(li,abs(mi)))
    poly = multiply(poly,{2*k:(-1)**k*comb(extra,k) for k in range(extra+1)})
    coeffs = {}
    for ell in range(la+li,M-1,-1):
        power = ell-M
        if not poly.get(power):
            continue
        basis_p = associated(ell,M)
        c = poly[power]/basis_p[power]
        coeffs[ell] = c
        for k,v in basis_p.items():
            poly[k] = poly.get(k,0)-c*v
    assert not any(poly.values())
    return coeffs


@cache
def radial(n,ell):
    k = n-ell-1
    return {ell+i:F((-1)**i*comb(k+2*ell+1,k-i),factorial(i))*F(2,n)**i
            for i in range(k+1)}


def angular_norm(ell,m):
    m = abs(m)
    return F(factorial(ell+m),(2*ell+1)*factorial(ell-m))


@cache
def norm(orb):
    n,l,m,_ = orb
    r2=multiply(radial(n,l),radial(n,l))
    return angular_norm(l,m)*sum(v*factorial(2+j)*F(n,2)**(3+j) for j,v in r2.items())


@cache
def slater_radial(k,ai,bj):
    if ai>bj:
        return slater_radial(k,bj,ai)
    (na,la),(ni,li)=ai
    (nb,lb),(nj,lj)=bj
    a=F(1,na)+F(1,ni)
    b=F(1,nb)+F(1,nj)
    pa=multiply(radial(na,la),radial(ni,li))
    pb=multiply(radial(nb,lb),radial(nj,lj))
    return sum(c*v*(triangle_integral(a,1+t-k,b,2+s+k)+
                    triangle_integral(b,1+s-k,a,2+t+k))
               for t,c in pa.items() for s,v in pb.items())


@cache
def raw_direct(a,b,i,j):
    if a[3]!=i[3] or b[3]!=j[3] or a[2]+b[2]!=i[2]+j[2]:
        return F(0)
    A=angular_product(a[1],a[2],i[1],i[2])
    B=angular_product(b[1],b[2],j[1],j[2])
    u=abs(i[2]-a[2])
    ai=tuple(sorted((a[:2],i[:2])))
    bj=tuple(sorted((b[:2],j[:2])))
    return sum((A[k]*B[k]*angular_norm(k,u)/(2*k+1)*slater_radial(k,ai,bj)
                for k in A.keys()&B.keys()),F(0))


@cache
def raw_pair(a,b,i,j):
    return raw_direct(a,b,i,j)-raw_direct(a,b,j,i)


def grid_value(c,squared_norm):
    """Round c/sqrt(squared_norm) towards zero on the 2^-BITS grid."""
    t = (GRID*c)**2/squared_norm
    v = isqrt(t.numerator//t.denominator)
    return -v if c<0 else v


def orbitals(n):
    return tuple((n,l,m,s) for l in range(n) for m in range(-l,l+1) for s in (1,-1))


class Shell:
    def __init__(self,n):
        self.n = n
        self.orbs = orbitals(n)
        core = sum((orbitals(k) for k in range(1,n)),())
        self.core = sum((raw_pair(a,b,a,b)/(norm(a)*norm(b)) for a,b in combinations(core,2)),
                        F(0))
        self.core_field = [sum((raw_pair(i,a,i,a)/(norm(i)*norm(a)) for a in core),F(0))
                           for i in self.orbs]
        for o,v in zip(self.orbs,self.core_field):
            assert v == self.core_field[self.orbs.index((n,o[1],0,1))]
        self.pairs = defaultdict(list)
        self.diag = {}
        self.double = defaultdict(list)
        self.single = {}
        self.single_raw = {}
        for i,j in combinations(range(len(self.orbs)),2):
            a,b = self.orbs[i],self.orbs[j]
            self.pairs[a[2]+b[2],a[3]+b[3]].append((i,j))
            self.diag[i,j] = raw_pair(a,b,a,b)/(norm(a)*norm(b))
        for group in self.pairs.values():
            for (i,j),(a,b) in combinations(group,2):
                if len({i,j,a,b})<4:
                    continue
                ai,aj,aa,ab = (self.orbs[k] for k in (i,j,a,b))
                c = raw_pair(aa,ab,ai,aj)
                if c:
                    v=grid_value(c,norm(ai)*norm(aj)*norm(aa)*norm(ab))
                    self.double[i,j].append((a,b,v))
                    self.double[a,b].append((i,j,v))
        for i,oi in enumerate(self.orbs):
            self.single[i]=[]
            for a,oa in enumerate(self.orbs):
                if oi[2:] != oa[2:] or a==i or (oi[1]-oa[1])%2:
                    continue
                self.single[i].append(a)
                for j,oj in enumerate(self.orbs):
                    self.single_raw[a,i,j]=raw_pair(oa,oj,oi,oj)/norm(oj)

    def states(self,k):
        idx=range(len(self.orbs))
        return [det for det in combinations(idx,k)
                if sum(self.orbs[i][2] for i in det)==0 and
                sum(self.orbs[i][3] for i in det)==k%2]

    @cache
    def mixed_single(self,a,i,spec):
        raw = sum((self.single_raw[a,i,j] for j in spec),F(0))
        return grid_value(raw,norm(self.orbs[a])*norm(self.orbs[i]))

    def matrix(self,k):
        """Return integer symmetric matrix, with entrywise error <= 1/GRID."""
        import numpy as np
        states=self.states(k)
        ids={sum(1<<i for i in det):k for k,det in enumerate(states)}
        h=np.zeros((len(ids),len(ids)),dtype=np.int64)
        for row,det in enumerate(states):
            mask=sum(1<<i for i in det)
            energy=sum((self.core_field[i] for i in det),F(0))
            energy+=sum((self.diag[ij] for ij in combinations(det,2)),F(0))
            h[row,row]=grid_value(energy,F(1))
            for i in det:
                mi=mask^(1<<i)
                spec=tuple(j for j in det if j!=i)
                for a in self.single[i]:
                    if mask & (1<<a):
                        continue
                    col=ids[mi|(1<<a)]
                    if col<=row:
                        continue
                    flips=(mask&((1<<i)-1)).bit_count()+(mi&((1<<a)-1)).bit_count()
                    h[row,col]=h[col,row]=(-1)**flips*self.mixed_single(a,i,spec)
            for i,j in combinations(det,2):
                mi=mask^(1<<i)
                mij=mi^(1<<j)
                p=(mask&((1<<i)-1)).bit_count()+(mi&((1<<j)-1)).bit_count()
                for a,b,v in self.double[i,j]:
                    if mask & ((1<<a)|(1<<b)):
                        continue
                    col=ids[mij|(1<<a)|(1<<b)]
                    if col<=row:
                        continue
                    q=(mij&((1<<b)-1)).bit_count()+(mij&((1<<a)-1)).bit_count()
                    h[row,col]=h[col,row]=(-1)**(p+q)*v
        return states,h
