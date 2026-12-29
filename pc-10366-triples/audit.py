"""Supplementary checks. Replaces the cosine bounds, shares the box logic and data."""
from math import comb, factorial, isqrt
from itertools import product, combinations
import angles as A
from angles import F, M, B

def bernstein(j):
    # At degree l the Bernstein coefficients on [-1,1] are
    # (-1)^(l-i) binom(l,i). Raise to degree 16 using (v+(1-v))^(16-l).
    K=factorial(16)
    v=[0]*17
    for l,row in M.items():
        for i in range(l+1):
            for p in range(17-l):
                v[i+p]+=row[j]*(-1)**(l-i)*comb(l,i)**2*comb(16-l,p)*(K//comb(16,i+p))
    # Exact midpoint de Casteljau recursion with a common binary scale.
    out=[]
    def split(x,n):
        if not n:
            out.append((min(x)//den,-((-max(x))//den)))
            return
        left=[]; right=[]
        for k in range(16,-1,-1):
            left.append(x[0]<<k)
            right.append(x[-1]<<k)
            x=[a+b for a,b in zip(x,x[1:])]
        split(left,n-1)
        split(right[::-1],n-1)
    depth=(2*A.N).bit_length()-1
    assert 2**depth==2*A.N
    den=K<<(16*depth)
    split(v,depth)
    lows=[[a for a,b in out]]
    highs=[[b for a,b in out]]
    for p in range(depth):
        k=1<<p
        lo,hi=lows[-1],highs[-1]
        lows.append(list(map(min,lo,lo[k:])))
        highs.append(list(map(max,hi,hi[k:])))
    return lows,highs

def polys(t):
    return [sum(comb(l,i)**2*(t-1)**(l-i)*(t+1)**i for i in range(l+1))/2**l
            for l in range(17)]

def finite(d):
    # Distances squared. Compare ordered triples directly to unordered pair charges.
    n=len(d)
    w={}; u={}
    for i in range(n):
        for j in range(n):
            if i==j or not A.T**2<=d[i][j]<=A.U**2:
                continue
            x=d[i][j]
            r=F(isqrt(x.numerator),isqrt(x.denominator))
            assert r*r==x
            u[i,j]=25*(r-F('1.142'))
            w[i,j]=1-u[i,j]**2/F('1.21')
    def kernel(t,x,y):
        ps=polys(t)
        return sum(ps[l]*(a+b*(x+y)+c*x*y) for l,(a,b,c) in M.items())/B
    charges={}
    for i in range(n):
        neighbors=[j for j in range(n) if (i,j) in w]
        mass=sum(w[i,j] for j in neighbors)
        gram=F(0)
        for j,k in product(neighbors,repeat=2):
            xy=d[i][j]*d[i][k]
            p=F(isqrt(xy.numerator),isqrt(xy.denominator))
            assert p*p==xy
            t=(d[i][j]+d[i][k]-d[j][k])/(2*p)
            assert abs(t)<=1
            v=w[i,j]*w[i,k]*kernel(t,u[i,j],u[i,k])
            charges.setdefault(tuple(sorted((j,k))),[]).append(v)
            gram+=v
        assert gram>=A.L*mass*mass
    total=F(0)
    for (i,j),q in charges.items():
        if i==j:total+=sum(q)/2
        else:
            m=6-sum(d[i][j]>F(z,100)**2 for z in (132,168,192,208,216))
            assert len(q)%2==0 and len(q)<=2*m
            total+=max(max(q),0)*m
    assert total-12*A.L*sum(w.values())>=-72*A.L*n

def samples():
    v=[(0,0,0)]+[p for p in product((-1,0,1),repeat=3) if p.count(0)==1]
    finite([[sum((a-b)**2 for a,b in zip(x,y))*F('1.14')**2/2 for x in v] for y in v])
    d=[[F(0)]*4 for _ in range(4)]
    for (i,j),a in zip(combinations(range(4),2),(1102,1117,1131,1142,1158,1182)):
        d[i][j]=d[j][i]=F(a,1000)**2
    finite(d)
    print('PASS direct ordered / unordered sums on two finite tests',flush=True)

if __name__=='__main__':
    assert __debug__
    samples()
    A.make_range=bernstein
    A.check()
    print('PASS alternative cosine enclosures')
