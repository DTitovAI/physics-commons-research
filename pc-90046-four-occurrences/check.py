"""Exact certificates for the four-letter trace inequality. Standard library only."""
from collections import defaultdict
from math import comb
from pathlib import Path
import json
assert __debug__, "run with assertions enabled"
COUNTS = (*range(5,17),18,20,22,24)
R = 65536

def pd(C):
    # Store the lower triangle. Round every Schur complement down in PSD order.
    A = [[x << 32 for x in row[:i+1]] for i,row in enumerate(C)]
    for k in range(len(A)):
        t=A[k][k]
        assert t>0, (k,t)
        for i in range(k+1,len(A)):
            v=A[i][k]
            for j in range(k+1,i+1):
                A[i][j]-=(v*A[j][k])//t
            A[i][i]-=len(A)-1-k

def cycle(P,x,y,z,w,amount):
    for a,b,c,d in ((x,y,z,w),(x,w,z,y)):
        for u in ((a,b,c,d),(b,c,d,a),(c,d,a,b),(d,a,b,c)):
            P[u]+=amount

def check(cert):
    n,p,S=cert['n'],cert['p'],cert['scale']
    assert type(S) is int and S>0 and p==(4 if n%2 else 2)
    D=n*p//2
    P=defaultdict(int)
    anchor=0
    sizes=[]
    for b in cert['blocks']:
        r,G,T=b['weight'],b['groups'],b['triangle']
        assert r in (0,1)
        m=len(G)
        sizes.append(m)
        assert len(T)==m*(m+1)//2 and all(type(a) is int for a in T)
        for g in G:
            assert len(g)>0
            for e in g:
                assert len(e)==3 and all(type(c) is int and c>=0 for c in e)
                assert sum(e)==D-r
        M=[[T[max(i,j)*(max(i,j)+1)//2+min(i,j)] for j in range(m)] for i in range(m)]
        assert all(sum(x*len(g) for x,g in zip(row,G))==0 for row in M)
        for i,g in enumerate(G):
            for j,h in enumerate(G):
                for a,c,d in g:
                    for e,f,u in h:
                        cycle(P,r+a+e,c,r+d+u,f,M[i][j])
        U=[0]*m
        if r==0 and [[D//2,0,D//2]] in G:
            anchor+=1
            for l,c in enumerate((1,-2,1)):
                h=(D-l*p)//2
                U[G.index([[h,l*p,h]])]=c
        assert sum(u*len(g) for u,g in zip(U,G))==0
        pd([[R*M[i][j]-S*U[i]*U[j] for j in range(m-1)] for i in range(m-1)])
    assert anchor==1
    H=comb(n+3,3)
    for i in range(n+1):
        for j in range(n+1-i):
            for k in range(n+1-i-j):
                P[p*i,p*j,p*k,p*(n-i-j-k)]-=8*S
    P[(n*p//4,)*4]+=8*S*H
    assert all(v==0 for v in P.values())
    return sizes,len(P)

def direct():
    # An unrelated integer matrix recurrence. These are diagnostic examples.
    dim=3
    I=[[int(i==j)for j in range(dim)]for i in range(dim)]
    Z=[[0]*dim for _ in I]
    def prod(A,B):
        return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]
    def tr(A):
        return sum(A[j][j]for j in range(dim))
    def power(A,k):
        X=I
        for _ in range(k):
            X=prod(X,A)
        return X
    def diag(x):
        return [[i*j for j in row] for i,row in zip(x,I)]
    total=0
    for roots in [(0,1,2),(1,1,2)]:
        a=[x**4 for x in roots]
        A=diag(a)
        for B in ([[1,2,3],[2,-1,4],[3,4,0]], [[1,-1,0],[-1,2,1],[0,1,1]], diag([1,-2,3])):
            S={(0,0):I}
            for n in range(max(COUNTS)+1):
                for j in range(5):
                    if n+j==0:
                        continue
                    U=prod(A,S.get((n-1,j),Z))
                    V=prod(B,S.get((n,j-1),Z))
                    S[n,j]=[[u+v for u,v in zip(ur,vr)]for ur,vr in zip(U,V)]
                if n not in COUNTS:
                    continue
                H=comb(n+4,4)
                L=comb(n+3,3)
                D=prod(diag([x**n for x in roots]),B)
                gap=tr(S[n,4])-H*tr(power(D,4))
                error=sum(a[i]**(n-4)*sum(B[i][j]**2*(a[i]-a[j])**2 for j in range(dim))**2 for i in range(dim))
                assert R*L*gap>=H*error
                assert (gap==0)==(error==0)
                total+=1
    print('direct integer word comparisons',total)


if __name__=='__main__':
    certificates=[]
    for name in ('four-a.json','four-b.json'):
        certificates.extend(json.loads(Path(__file__).with_name(name).read_text()))
    assert [c['n']for c in certificates]==list(COUNTS)
    for cert in certificates:
        sizes,slots=check(cert)
        print('n',cert['n'],'scale',cert['scale'],'sizes',*sizes,'coefficient slots',slots,'OK')
    direct()
    print('finite checks passed')
