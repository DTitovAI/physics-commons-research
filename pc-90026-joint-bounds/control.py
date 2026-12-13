"""Optional regression on the two public rational controls in Zhang's v1.0.0.
Pass paths to pair43.json and pair54.json in that order. No network access.
"""
import hashlib,json,sys
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

def mat(a):return [list(map(Q,row)) for row in a]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mv(A,b):return [dot(a,b) for a in A]
def pair(a,b):return [x*y for x,y in zip(a,b)]
def lower_solve(A,Z):
    L=[]
    for i,z in enumerate(Z):
        L.append([(v-sum(A[i][k]*L[k][j] for k in range(i)))/A[i][i]
                  for j,v in enumerate(z)])
    return L

def trial(path,p,numer,digest):
    raw=Path(path).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==digest
    v=json.loads(raw)
    A,T=mat(v['A']),mat(v['At'])
    b,bt=mat([v['b'],v['bt']])
    n=len(b)
    assert n==p+1
    R=11*Q(numer,10**24)
    c=list(map(sum,A))
    assert c==list(map(sum,T))
    mats=(A,T)
    cs=(c,list(map(sum,T)))
    count=0
    for u in (b,bt):
        assert sum(u)==1
        count+=1
        for x in cs:
            assert dot(u,x)==Q(1,2)
            count+=1
        for i,j in product(range(2),repeat=2):
            assert dot(u,mv(mats[i],cs[j]))==Q(1,6)
            count+=1
            if j>=i:
                assert dot(u,pair(cs[i],cs[j]))==Q(1,3)
                count+=1
        if p==4:
            for i,j,k in product(range(2),repeat=3):
                assert dot(u,mv(mats[i],mv(mats[j],cs[k])))==Q(1,24)
                assert dot(u,pair(cs[i],mv(mats[j],cs[k])))==Q(1,8)
                count+=2
                if j<=k:
                    assert dot(u,mv(mats[i],pair(cs[j],cs[k])))==Q(1,12)
                    count+=1
                if i<=j<=k:
                    assert dot(u,pair(cs[i],pair(cs[j],cs[k])))==Q(1,4)
                    count+=1
    assert count=={3:20,4:72}[p]
    S=[row+[Q(0)] for row in A+[b]]
    U=[[(x+10*y)/11 for x,y in zip(row,other)]+[Q(0)] for row,other in zip(A+[b],T+[bt])]
    G=[[int(i==j)+R*x for j,x in enumerate(row)] for i,row in enumerate(U)]
    scale=lambda A:[[R*x for x in row] for row in A]
    B=lower_solve(G,scale(U))
    D=lower_solve(G,scale(S))
    t=list(map(sum,B))
    assert t==list(map(sum,D)) and max(t)<=1
    assert all(0<=x<=11*y for a,e in zip(D,B) for x,y in zip(a,e))
    assert all(D[i][j]==0 for i in range(n+1) for j in range(i,n+1))
    a=c+[Q(1)]
    assert a==[x/R+y for x,y in zip(t,mv(B,a))]
    assert all(row[0]<=y/R for row,y in zip(U,t))
    if p==3 and b!=bt:
        j=next(i for i,y in enumerate(c) if y>0)
        h,d=c[j],U[j][j]
        for i,x in enumerate(mv(S,a)):
            y=a[i]
            assert mv(U,a)[i]==d*y+(1-3*d)*x+(d/2 if i==n else 0)
            assert y==(1/R+d)*t[i]+(1-3*d)*mv(D,a)[i]+(R*d/2 if i==n else 0)
            if i<n: assert y*y==h*y+(2-3*h)*x
    else:
        assert all(R*x<=1 for x in b)
    print(n,p,count,"colored conditions and transition checks exact, equal weights:",b==bt)

if __name__=='__main__':
    if not __debug__: raise RuntimeError("enable assertions")
    trial(sys.argv[1],3,283670137956955972917686,"3e3c4b899d2ceb070f68c8515bdf370d74e1a161ee845af04341ad499f465cce")
    trial(sys.argv[2],4,200086605759316674323554,"0149c4cfe1217afdf3ce28c7ef7be32e0a7acdd3654dae9ba349ca4f522542cf")
