"""Atomic shell certificate. Python >= 3.9, standard library, no floating proof steps."""
from pathlib import Path
from math import prod, factorial, isqrt, comb
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
import json,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
if __name__=='__main__' and '--original' in sys.argv:
    from integrals import Shell,norm,raw_pair
else:
    from alternate import Shell,norm,raw_pair
if not __debug__:raise SystemExit("assertions required")
ROOT=Path(__file__).resolve().parent
B=10**24
H=B**4
T=10**12

def root(sign,r):
    # signed sqrt(r), truncated on the 1/B grid
    return sign*isqrt((r.numerator*B**2)//r.denominator)

def enclose(bank,key,weight,*factors):
    # intervals scaled by H. Each entry of factors has absolute error <=1 at scale B.
    p=prod(factors)
    rad=prod(1+abs(z) for z in factors)-abs(p)
    m=B**(4-len(factors))
    bank[key][0]+=weight*m*p
    bank[key][1]+=abs(weight)*m*rad

def sectors(n,dual=False):
    res={}
    for l in range(n):
        for h in range(0 if dual else l,n):
            for J in range(abs(l-h),l+h+1):
                for S in range(2):
                    if not dual and l==h and (J+S)%2:continue
                    res.setdefault((J,S,(l+h)%2),[]).append((l,h))
    return res

@lru_cache(None)
def orbital(l,m,h,p,J):
    M=m+p
    if abs(M)>J or not abs(l-h)<=J<=l+h:return (1,F(0))
    a,b,c=l+h-J,l-h+J,-l+h+J
    scale=F((2*J+1)*prod(factorial(i) for i in
        (a,b,c,J+M,J-M,l-m,l+m,h-p,h+p)),factorial(l+h+J+1))
    u=F()
    for k in range(a+1):
        w=k,a-k,l-m-k,h+p-k,J-h+m+k,J-l-p+k
        if min(w)>=0:u+=F((-1)**k,prod(factorial(i) for i in w))
    return (1 if u>=0 else -1,scale*u*u)

@lru_cache(None)
def coupling(a,b,J,S,dual):
    _,l,m,t=a
    _,h,p,v=b
    phase=(-1 if (min(m,0)+min(p,0))%2 else 1)
    if dual:
        phase*=(-1)**(h-p+(1-v)//2)
        p,v=-p,-v
    sign,r=orbital(l,m,h,p,J)
    if t==v:
        if S==0:return 0
    else:
        r/=2
        if S==0:phase*=t
    if l==h and not dual:r*=2
    q=root(sign*phase,r)
    assert q or r==0
    return q

@lru_cache(None)
def elem(a,b,c,d):
    v=raw_pair(a,b,c,d)
    return root(1 if v>=0 else -1,v*v/prod(norm(o) for o in (a,b,c,d)))

def triangle(m):
    return ((i,j) for i in range(m) for j in range(i+1))

def construct(n):
    shell=Shell(n)
    os=shell.orbs
    D=len(os)
    lidx=[o[1] for o in os]
    buckets=[[i for i,l in enumerate(lidx) if l==p] for p in range(n)]
    dims=list(map(len,buckets))
    cost=defaultdict(lambda:[0,0])
    blocks=[]
    # variables 0...n-1: f_l. Then real lower triangles of P.
    nv=n
    contraction=[]
    rep=defaultdict(dict)
    for (J,S,_),labels in sectors(n).items():
        d=(2*J+1)*(2*S+1)
        idx={}
        for i,j in triangle(len(labels)):
            idx[i,j]=idx[j,i]=nv
            if i==j:contraction.append((nv,d,*labels[i]))
            nv+=1
        zero=[]
        for i,(l,h) in enumerate(labels):
            for a in buckets[l]:
                for b in buckets[h]:
                    if a>=b:continue
                    u=coupling(os[a],os[b],J,S,False)
                    if u:
                        rep[a,b][J,S]=i,u,idx
                        if os[a][2]+os[b][2]==0 and os[a][3]+os[b][3]==0:zero.append((a,b,i,u))
        for a,b,i,u in zero:
            for c,e,j,v in zero:
                enclose(cost,idx[i,j],d,u,v,elem(os[a],os[b],os[c],os[e]))
        for typ in ('P','Q'):
            rows=[]
            for i,j in triangle(len(labels)):
                m=defaultdict(lambda:[0,0])
                m[idx[i,j]][0]=H
                if typ=='Q' and i==j:
                    for l in labels[i]:m[l][0]-=H
                    m[-1][0]=H
                rows.append(m)
            blocks.append((len(labels),rows))
    for l,bucket in enumerate(buckets):
        q=shell.core_field[bucket[0]]*dims[l]*H
        cost[l][0]=q.numerator//q.denominator
        cost[l][1]=1
    # Quadratic tests of one-body operators. No completeness needed for this list.
    for (J,S,_),labels in sectors(n,True).items():
        vecs=[[(i,j,coupling(os[i],os[j],J,S,True))
               for i in buckets[l] for j in buckets[h] if os[i][2:]==os[j][2:]]
              for l,h in labels]
        rows=[]
        for x,y in triangle(len(labels)):
            m=defaultdict(lambda:[0,0])
            for i,j,u in vecs[x]:
                for k,l,v in vecs[y]:
                    if u==0 or v==0:continue
                    if i==k and j==l:enclose(m,lidx[j],1,u,v)
                    if j==k or l==i:continue
                    sg=-(1 if j<k else -1)*(1 if l<i else -1)
                    aa=rep[min(j,k),max(j,k)]
                    bb=rep[min(l,i),max(l,i)]
                    assert os[j][2]+os[k][2]==os[l][2]+os[i][2] and os[j][3]+os[k][3]==os[l][3]+os[i][3]
                    for key in aa.keys() & bb.keys():
                        a,w,ix=aa[key]
                        b,z,iy=bb[key]
                        if ix is iy:enclose(m,ix[a,b],sg,u,v,w,z)
            rows.append(m)
        blocks.append((len(labels),rows))
    order=sorted(range(D),key=lambda i:(lidx[i],-os[i][3],-os[i][2]))
    up=[F(0)]
    for t,i in enumerate(order):
        inc=shell.core_field[i]+sum(shell.diag[min(i,j),max(i,j)] for j in order[:t])
        up.append(up[-1]+inc)
    return nv,cost,contraction,dims,blocks,up

def bound(data,k,ints):
    nv,cost,contraction,dims,blocks,up=data
    n=len(dims)
    assert all(type(i) is int for i in ints)
    vals=iter(ints)
    alpha=[next(vals)*T for _ in range(n)]
    beta=next(vals)*T
    r=[cost[i][0]*T*T for i in range(nv)]+[-H*k*beta]
    rad=[cost[i][1]*T*T for i in range(nv)]+[0]
    for l,x in enumerate(dims):r[l]+=H*x*(beta-(k-1)*alpha[l])
    for i,d,l,h in contraction:r[i]+=H*d*(alpha[l]+alpha[h])
    for size,rows in blocks:
        # nonnegative dual multiplier L L^T
        L=[[next(vals) for _ in range(i+1)] for i in range(size)]
        for (i,j),row in zip(triangle(size),rows):
            z=(2 if i!=j else 1)*sum(u*v for u,v in zip(L[i],L[j]))
            for a,(x,y) in row.items():
                r[a]-=z*x
                rad[a]+=abs(z)*y
    assert next(vals,None) is None
    loss=sum(abs(r[i])+rad[i] for i in range(n))
    loss+=min(4*n-2,comb(k,2))*sum(abs(r[i])+rad[i] for i in range(n,nv))
    return F(r[-1]-rad[-1]-loss,H*T*T),F(loss,H*T*T)

def lower6(q):
    return str(q.numerator*10**6//q.denominator)+'/1000000'

def main():
    for n in range(1,7):
        data=construct(n)
        a=json.loads((ROOT/f'factors{n}.json').read_text())
        U=data[-1]
        assert len(a)==len(U)==2*n*n+1
        tests=[bound(data,k,ints) for k,ints in enumerate(a)]
        L=[x for x,y in tests]
        assert all(x<=y for x,y in zip(L,U))
        worst,t=min((L[k-1]+L[k+1]-2*U[k],k) for k in range(1,len(U)-1))
        print('shell',n,'variables',data[0],'occupations',len(a),'least margin >=',lower6(worst),'at',t,flush=True)
        assert worst>F(1,200)
    print('All open-shell signed first-order differences through N=181 exceed 1/200.')
    assert 2*183*comb(183,2)*7<43000000<6600**2
    assert F(15,6272)-F(6600,10**13)>F(1,500)
    assert F(10**13,200)-2*43000000*500==7000000000
    print('Z >= 10^13 suffices with the elementary full-space remainder.')

if __name__=='__main__':main()
