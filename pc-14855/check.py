"""Reproducible exact samples and tests of the finite criteria, no dependencies."""
from itertools import combinations, product
from math import comb
from fractions import Fraction as F

def inclusion(A,p,D,z,q,i,j):
    """Original size A+D. Condition on the counts in each unshuffled part."""
    K,L=A+p,D+z
    f=[F(comb(A,r),comb(K,r)) for r in range(K+1)]
    g=[F(comb(D,r),comb(L,r)) for r in range(L+1)]
    c=[F()]*(A+D+1)
    for r in range(min(K-i,A)+1):
        for s in range(min(L-j,D)+1):
            for t in range(min(i+j,A+D-r-s)+1):
                w=sum(comb(i,u)*comb(j,t-u)*f[r+u]*g[s+t-u]
                      for u in range(max(t-j,0),min(t,i)+1))
                c[r+s+t]+=F(comb(K-i,r)*comb(L-j,s),comb(i+j+q,t))*w*w
    return c

def brute(A,p,D,z,q,i,j):
    # Directly average all images of the chosen subsets using bit masks.
    K,L=A+p,D+z
    n=K+L+q
    H=list(range(i))+list(range(K,K+j))+list(range(K+L,n))
    Hmask=sum(1<<x for x in H)
    nu={}
    for first in combinations(range(K),A):
        for second in combinations(range(K,K+L),D):
            mask=sum(1<<x for x in first+second)
            t=bin(mask&Hmask).count("1")
            for image in combinations(H,t):
                b=(mask&~Hmask)+sum(1<<x for x in image)
                if A+D>n-A-D:
                    b^=(1<<n)-1
                val=F(1,comb(K,A)*comb(L,D)*comb(len(H),t))
                nu[b]=nu.get(b,0)+val
    assert sum(nu.values())==1
    m=min(A+D,n-A-D)
    overlap=[F()]*(m+1)
    for x,a in nu.items():
        for y,b in nu.items():
            overlap[bin(x&y).count("1")]+=a*b
    return [sum(comb(v,k)*u for v,u in enumerate(overlap)) for k in range(m+1)]

def tilted(c,a):
    m=len(c)-1
    b=F(1,a+m+1)
    out=[]
    for k,t in enumerate(c):
        out.append(b*t)
        if k<m:
            b*=F(k+1,a+m-k)
    return out

def mean(v):
    return sum(k*x for k,x in enumerate(v))/sum(v)
def recurrence(m,n,a):
    v=[F(0),F(1)]
    for k in range(1,m):
        v.append(v[-1]*F((k+1)*(m-k)**2,k*(n-1-k)*(m+a-k)))
    return v

count=links=tests=0
for A,D,p,z,q in product((1,2),(1,2),(0,1),(0,1),(1,2)):
    K,L=A+p,D+z
    n=K+L+q
    m=min(A+D,n-A-D)
    arr={}
    for i,j in product(range(K+1),range(L+1)):
        h=brute(A,p,D,z,q,i,j)
        if m==A+D:
            assert h==inclusion(A,p,D,z,q,i,j)
        count+=1
        for pair in ((i-1,j),(i,j-1)):
            if pair not in arr:
                continue
            loss=[x-y for x,y in zip(arr[pair],h)]
            assert min(loss)>=0
            for k in range(1,m):
                assert k*(n-1-k)*loss[k+1]>=(m-k)**2*loss[k]
            links+=1
        arr[i,j]=h
    for a in range(6):
        v=recurrence(m,n,a)
        u=tilted(arr[0,0],a)
        rho=F(A*p,K)+F(D*z,L)
        if a>=m-2*rho-F(max(0,m-4)**2,n):
            assert mean(u)<mean(v)
        if mean(u)>=mean(v):
            continue
        for C in (1,3):
            old=None
            for b in range(6):
                r=[F()]*(m+1)
                for (i,j),vec in arr.items():
                    mul=F(comb(K,i)*comb(b,i)*comb(L,j)*comb(C,j),q+i+j+1)
                    r=[x+mul*y for x,y in zip(r,vec)]
                avg=mean(tilted(r,a))
                if old is not None:
                    assert avg<old
                    tests+=1
                old=avg
print("direct subset laws, one-site updates, averaged comparisons",count,links,tests)
for r in range(6,101):
    m,n,rho=4*r,8*r,F(4*r,3)
    assert m-2*rho-F((m-4)**2,n)<=0
    assert mean(recurrence(m,n,0))>(m-rho)/rho
a,b=(inclusion(2,18,10,3,19,i,4) for i in (19,20))
det=a[6]*b[5]-a[5]*b[6]
assert det==F(-623125242726024069,5248468525857617203000)
print("conditional minor",det)
# Full lattice box for all n>=15. Each corner is a quadratic in n.
corners=[]
for A,D,p,z,q in product((1,5),repeat=5):
    J,H=A+D,p+z+q
    rho=F(A*p,A+p)+F(D*z,D+z)
    coef=(1+2*rho)*(J+H)-J*H
    assert coef>0 and 30*coef>8*H
    corners.append((225*coef-120*H+16,(A,D,p,z,q)))
assert min(corners)==(1,(5,5,1,1,5))
print("box corners",len(corners),"minimum at n=15",min(corners)[0])
print("PASS")
