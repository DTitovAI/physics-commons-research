"""Certified lower bounds. Python 3, integer/rational arithmetic only."""
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache

PI=Q(314159265,100000000)
L=list(map(Q,[18,38,46,65,80,94,112,124,139,152,165,175,195,209,219,232,'240.5',266,274,291]))
X=1<<176
def scale(a):
    x=a*X
    return x.numerator//x.denominator,-((-x.numerator)//x.denominator)
def divide(a,b):
    assert b[0]*b[1]>0
    lo=min(x*X//y for x in a for y in b)
    hi=-min(-x*X//y for x in a for y in b)
    return lo,hi

def negative(A):
    # Sparse upper triangles at scale X. A failed interval pivot never certifies.
    count=0
    for i,row in enumerate(A):
        v=row.pop(i)
        if v[0]<=0<=v[1]:return None
        if v[1]<0:count+=1
        items=sorted(row.items())
        for r,(j,b) in enumerate(items):
            T=A[j]
            x,y=divide(b,v)
            for k,(a,c) in items[r:]:
                t=x*a,x*c,y*a,y*c
                u,w=T.get(k,(0,0))
                T[k]=(u+(-max(t))//X,w-min(t)//X)
    return count
@lru_cache(None)
def pattern(d,p,s):
    I=[(n,m) for n in range(p,d+1,2) for m in range(p or (2 if s<0 else 0),n+1,2)]
    J={t:i for i,t in enumerate(I)}
    a=[]
    for i,(n,m) in enumerate(I):
        g=1 if m==0 else 2
        t=s if m==1 else 0
        a.append((i,i,g*(n+2)*(2+t),g*(n+2)*(2-t),g*(Q(1,n+1)+Q(1+(n+2>d),n+3))))
        if (n,m-2) in J:a.append((J[n,m-2],i,2*(n+2),-2*(n+2),Q(0)))
        if (n-2,m) in J:a.append((J[n-2,m],i,0,0,-Q(g,n+1)))
    return len(I),a
def block(d,p,s,l,u,t):
    N,P=pattern(d,p,s)
    rows=[{} for _ in range(N)]
    for i,j,a,b,c in P:
        rows[i][j]=scale(a/u+b*l-t*c)
    return negative(rows)
def good(j,l,u,t):
    # 4(n+2)/u > t (2/(n+1)+2/(n+3)) for all n>d.
    d=max(12,isqrt(int(t*u))+3)
    assert 4*(d+3)/u>t*(Q(2,d+2)+Q(2,d+4))
    total=0
    for p in (0,1):
        for s in (1,-1):
            z=block(d,p,s,l,u,t)
            if z is None:return False
            total+=z
    return total<j
def cover(j,l,u,t,depth=0):
    if good(j,l,u,t):return 1
    assert depth<21,(j,l,u)
    m=(l+u)/2
    return cover(j,l,m,t,depth+1)+cover(j,m,u,t,depth+1)
def rectangle(j,T):
    # A unit-area rectangle of aspect ratio s >= 1.
    # Compare each frequency to the threshold over each interval.
    def test(l,u,n):
        count=sum(PI**2*(a*a/u+b*b*l)<T for a in range(1,j+1) for b in range(1,j+1))
        if count<j:return 1
        assert n>0,(j,l,u)
        m=(l+u)/2
        return test(l,m,n-1)+test(m,u,n-1)
    assert 30*PI**2>T
    return test(Q(1),Q(30),21)
def main():
    # Additional bounds for the exact ninth-level theorem.
    limit=Q('46.13')
    print('third level, away from disk',cover(3,Q(21,20),Q(10),limit/PI),rectangle(3,limit))
    M=[Q(0)]
    for j,v in enumerate(L,1):
        # s >= 10 for an ellipse, via its enclosing rectangle.
        s=Q(max(10,j))
        assert PI**3/4*min(40,s+j*j/s)>v
        n=cover(j,Q(1),Q(10),v/PI)
        m=rectangle(j,v)
        M.append(min(M[j-i]+L[i-1] for i in range(1,j+1)))
        print('k',j,'single',v,'intervals',n,m,'union',M[-1],flush=True)
if __name__=='__main__':main()
