"""Finite-field evaluation of ordered helicity sums at nonsingular points."""
from itertools import permutations, combinations
from math import prod
from functools import lru_cache

P=1000003
legs=tuple(range(6))
rings=[(0,)+a for a in permutations(legs[1:]) if a[0]<a[-1]]
def edges(a,skip=1):
    return {tuple(sorted((a[i],a[(i+skip)%6]))) for i in legs}
def opposite(i,j):
    common=edges(rings[i],3)&edges(rings[j],3)
    assert len(common)==1
    return next(iter(common))
pairs=[(i,j) for i,j in combinations(range(60),2) if not edges(rings[i])&edges(rings[j])]
tags=[opposite(i,j) for i,j in pairs]
assert len(pairs)==90

def det(a,b):
    return (a[0]*b[1]-a[1]*b[0])%P
def inv(a):
    return pow(a,-1,P)
def sample(seed):
    def number():
        nonlocal seed
        seed=(1664525*seed+1013904223)%2**32
        return seed%P
    lam=[(1,number()) for _ in legs]
    mu=[(number(),number()) for _ in range(4)]
    for i,j in [(4,5),(5,4)]:
        mu.append(tuple(-sum(det(lam[k],lam[j])*mu[k][t] for k in range(4))
                        *inv(det(lam[i],lam[j]))%P for t in range(2)))
    assert all(sum(lam[i][a]*mu[i][b] for i in legs)%P==0
               for a in range(2) for b in range(2))
    return lam,mu
def bracket(a):
    return [[det(x,y) for y in a] for x in a]
def partials(A,B,mu,orders,ref=(1,0)):
    # CSW rules for three negative helicities, with the internal minus on side L.
    @lru_cache(None)
    def cut(L):
        mass=sum(A[i][j]*B[i][j] for i,j in combinations(L,2))%P
        q=[sum(A[i][j]*det(mu[j],ref) for j in L)%P for i in legs]
        terms=[]
        for i in L:
            for j,k in combinations(sorted(set(legs)-set(L)),2):
                terms.append(((1<<i)+(1<<j)+(1<<k),pow(q[i]*A[j][k],4,P)))
        return q,inv(mass),terms
    out=[]
    for r in orders:
        e=[A[r[i]][r[(i+1)%6]] for i in legs]
        den=inv(prod(e)%P)
        vec=[0]*64
        for a,b in combinations(legs,2):
            vec[(1<<a)+(1<<b)]=pow(A[a][b],4,P)*den%P
        for i in legs:
            seq=r[i:]+r[:i]
            for k in (2,3,4):
                q,d,terms=cut(tuple(sorted(seq[:k])))
                f=inv(q[seq[0]]*q[seq[k-1]]*q[seq[k]]*q[seq[-1]]%P)
                fac=den*e[i-1]*e[(i+k-1)%6]*d*f%P
                for mask,z in terms:
                    vec[mask]+=fac*z
        out.append([a%P for a in vec])
    return out
def amplitudes(lam,mu,orders=rings,ref=(1,0)):
    A,B=bracket(lam),bracket(mu)
    return partials(A,B,mu,orders,ref),partials(B,A,lam,orders,ref)
def bilinears(v,w):
    masks=[k for k in range(64) if k.bit_count() in (2,3)]
    def form(i,j):
        return sum((2 if k.bit_count()==2 else 1)*
                   (v[i][k]*w[j][k]+w[i][k]*v[j][k]) for k in masks)%P
    # Channel i encodes the norm, (i,j) the real interference, i.e. half the Hermitian symmetrization.
    return [form(i,i)*inv(2)%P for i in range(60)]+[form(i,j)*inv(2)%P for i,j in pairs]
def six(row,leg):
    return (1296*sum(row[:60])+1728*sum(t for t,e in zip(row[60:],tags) if leg in e))%P
def eliminate(rows):
    pivots=[]
    mult=1
    for j in range(len(rows[0])):
        k=len(pivots)
        if k==len(rows):break
        i=next((i for i in range(k,len(rows)) if rows[i][j]),None)
        if i is None:continue
        pivots.append(j)
        rows[k],rows[i]=rows[i],rows[k]
        mult=mult*rows[k][j]*(1 if i==k else -1)%P
        lead=[x*inv(rows[k][j])%P for x in rows[k]]
        for m in range(k+1,len(rows)):
            scale=rows[m][j]
            rows[m]=[(x-scale*y)%P for x,y in zip(rows[m],lead)]
    return pivots,mult

basis=[(0,)+a+(5,) for a in permutations((1,2,3,4))]
idx=list(combinations(range(24),2))+[(i,i) for i in range(24)]
def expanded(v,w):
    masks=[k for k in range(64) if k.bit_count() in (2,3)]
    return [sum((2 if k.bit_count()==2 else 1)*(v[i][k]*w[j][k]+w[i][k]*v[j][k])
                 for k in masks)%P for i,j in idx]

if __name__=="__main__":
    if not __debug__:raise SystemExit("enable assertions")
    assert all(P%i for i in range(2,1001))
    rows=[]
    for seed in range(1,301):
        point=sample(seed)
        v,w=amplitudes(*point,orders=basis)
        if seed in (1,100,300):
            assert (v,w)==amplitudes(*point,orders=basis,ref=(3,7))
            row=bilinears(*amplitudes(*point))
            assert len({six(row,i) for i in legs})==1
        rows.append(expanded(v,w))
    pv,dm=eliminate(rows)
    print('helicity sum rank',len(pv),'determinant mod',P,'=',dm)
    assert len(pv)==300 and dm==404710
