"""Exact conditional-reflection check, twelve spins on a periodic line."""
from fractions import Fraction as Q
from itertools import product
n=12
cuts=(-1,1)
def side(j,i):
    # i is the forward edge index
    return 0 if (i-j)%n>=n//2 else 1
def distance(j,i):
    m=(2*i+1-2*j)%n
    return min(m,n-m)
def reflected(j,i):return (2*j-i-1)%n
regions=[[] for _ in range(4)]
for i in range(n):
    a=max(range(2),key=lambda k:distance(cuts[k],i))
    j=cuts[a]
    regions[2*a+side(j,i)].append(i)
    assert distance(j,i)>=3
for a,j in enumerate(cuts):
    assert side(j,-3)==0 and side(j,2)==1
    for b in [0,1]:
        for i in regions[2*a+b]:
            assert side(j,reflected(j,i))!=b
assert sum(map(len,regions))==12 and all(regions)

def check(u):
    # b=atanh(u), derivative taken with respect to u, Hamiltonian -sum spins_i spins_(i+1)
    u=Q(u)
    db=1/(1-u*u)
    def v(k):return (u**k+u**(n-k))/(1+u**n)
    def vprime(k):return (k*u**(k-1)+(n-k)*u**(n-k-1)-n*u**(n-1)*v(k))/(1+u**n)
    c,d=1+2*u,2-u
    expected=(2*d-c)*(v(2)-v(1)**2)+c*d*(vprime(2)-2*v(1)*vprime(1))
    # Each admissible edge word has exactly two spin preimages.
    w=[(1+u)**(n-h)*(1-u)**h/(2**(n-1)*(1+u**n)) for h in range(n+1)]
    # Precompute on ±1 and integer energy sums to limit exact-fraction overhead.
    m=v(1)
    xy=[{i:coef*(i-m) for i in [-1,1]} for coef in (c,d)]
    def vals(a,b,i,h):
        # Probe means are nonzero. Arbitrary additive shifts, including their
        # parameter derivatives, have already dropped out after centering.
        g=(i-m)
        return (2 if b==0 else -1)*g/2-db*xy[b][i]*(-h+len(regions[2*a+b])*m)
    U={(a,b,i,h):vals(a,b,i,h) for a in range(2) for b in range(2)
       for i in [-1,1] for h in range(-12,13)}
    # Integer counts are accumulated by sector with equal statistical weight.
    rows={}
    for e in product([-1,1],repeat=n):
        neg=e.count(-1)
        if neg%2:continue
        if neg not in rows:rows[neg]={}
        for a,j in enumerate(cuts):
            for b in (0,1):
                l,r=((-3,2) if b==0 else (2,-3))
                sites=regions[2*a+b]
                h=sum(e[i] for i in sites)
                rh=sum(e[reflected(j,i)] for i in sites)
                key=(a,b,e[l],e[reflected(j,l)],e[r],e[reflected(j,r)],h,rh)
                rows[neg][key]=rows[neg].get(key,0)+1
    arrays=[[Q(0)]*6 for _ in range(4)]
    for h,stats in rows.items():
        for (a,b,x,xr,y,yr,H,Hr),count in stats.items():
            g=U[a,b,x,H]
            gr=U[a,b,xr,Hr]
            B=xy[1-b]
            term=[g,gr,g*gr,B[y]*B[yr],g*B[y],Q(1)]
            for p,T in enumerate(term):
                arrays[2*a+b][p]+=count*w[h]*T
    total=Q(0)
    for m1,m2,mm,kk,cross,one in arrays:
        assert one==1 and m1==m2
        assert mm>=m1*m2 and kk>=0
        assert cross**2<=(mm-m1*m2)*kk
        total+=cross
    assert total==expected
    missing_energy=(2*d-c)*(v(2)-m*m)
    assert expected!=missing_energy
    if u==Q(4,5):assert missing_energy<0<total
    print('u',u,'derivative',float(total),'omitting energy',float(missing_energy),'4 RP inequalities exact')
if __name__=='__main__':
    print('edge partition',regions)
    for u in (Q(1,3),Q(2,3),Q(4,5),Q(9,10)):check(u)

if __name__=='__main__':
    from math import exp,log1p
    for p in [10,11,60,61]:
        z=exp(-2 if p%2==0 else -1)
        corr=(z+z**(4*p-1))/(1+z**(4*p))
        d=2*log1p(z**(2*p))-log1p(z**(4*p))
        assert abs(corr-z)<1e-14 and 0<=d<1e-8
        print('post-mesh chain',p,corr,d)
