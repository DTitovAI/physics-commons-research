"""Small dense checks of the saturated chart at the three-cluster tie.
No optimization or inference of a uniform threshold from samples.
"""
from math import sqrt, hypot
import random

def zero(n,m):
    return [[0.0]*m for i in range(n)]
def mul(A,B):
    return [[sum(a*b for a,b in zip(r,c)) for c in zip(*B)] for r in A]
def distance(A,B):
    return max(abs(a-b) for x,y in zip(A,B) for a,b in zip(x,y))
def solve(A,B):
    # A is positive definite for these tests
    n=len(A)
    M=[x+y for x,y in zip(A,B)]
    for i in range(n):
        p=M[i][i]
        assert p>0.25
        M[i]=[a/p for a in M[i]]
        for j in range(n):
            if j!=i:
                M[j]=[a-M[j][i]*b for a,b in zip(M[j],M[i])]
    return [r[n:] for r in M]
def sub(A,I,J):
    return [[A[i][j] for j in J] for i in I]
def build(labels,T,Z,a):
    # labels are +1,-1,0, in arbitrary order
    n=len(labels)
    W=[i+(n if j<0 else 0) for i,j in enumerate(labels) if j!=0]
    V=[i for i in range(2*n) if i not in W]
    R=zero(len(W),len(W))
    for step in range(30):
        X=[[a*t for t in r] for r in T]
        Y=[[a*z for z in r] for r in Z]
        for i,s in enumerate(labels):
            X[i][i]+=0.5*s
        for k,i0 in enumerate(W):
            i=i0%n
            for l,j0 in enumerate(W):
                j=j0%n
                if labels[i]==labels[j]:
                    X[i][j]+=labels[i]*R[k][l]
                else:
                    Y[i][j]+=R[k][l]
        M=[x+y for x,y in zip(X,Y)]+[y+[-v for v in x] for x,y in zip(X,Y)]
        L=sub(M,W,V)
        D=[[0.5*(i==j)-M[i][j] for j in V] for i in V]
        new=mul(L,solve(D,sub(M,V,W)))
        new=[[-x for x in r] for r in new]
        if distance(new,R)<1e-15:
            assert distance(sub(M,W,W),[[v+0.5*(i==j) for j,v in enumerate(r)]
                                         for i,r in enumerate(new)])<1e-13
            return M
        R=new
    raise AssertionError("chart iteration")
def jacobi(A):
    A=[r[:] for r in A]
    n=len(A)
    U=[[float(i==j) for j in range(n)] for i in range(n)]
    for sweep in range(60):
        changed=False
        for i in range(n):
            for j in range(i):
                if abs(A[i][j])<1e-15:
                    continue
                changed=True
                q=(A[j][j]-A[i][i])/(2*A[i][j])
                z=(1 if q>=0 else -1)/(abs(q)+hypot(1,q))
                c=1/hypot(1,z)
                s=c*z
                for B in (A,U):
                    for r in B:
                        r[i],r[j]=c*r[i]-s*r[j],s*r[i]+c*r[j]
                for k in range(n):
                    A[i][k],A[j][k]=c*A[i][k]-s*A[j][k],s*A[i][k]+c*A[j][k]
        if not changed:
            return [r[i] for i,r in enumerate(A)],U
    raise AssertionError("Jacobi iteration")
def score(M,labels):
    b,U=jacobi(M)
    n=len(labels)
    assert max(map(abs,b))<=0.5+1e-12
    for sign in (-1,1):
        assert sum(abs(x-sign*0.5)<1e-11 for x in b)==sum(t!=0 for t in labels)
    p=[(1+sqrt(2)-sqrt(1+4*x*x))/2+x for x in b]
    K=mul([[v*u for v,u in zip(p,r)] for r in U],list(zip(*U)))
    H=[1]*n+[-1]*n
    return sum(H[i]*H[j]*v*v for i,r in enumerate(K) for j,v in enumerate(r))/2
def flip(A,S):
    return [[v*S[i]*S[j] for j,v in enumerate(r)] for i,r in enumerate(A)]
rng=random.Random(772121)
count=0
for labels in [[1,-1,0],[0,1,-1,0,-1],[1,1,-1,-1,0,0,0,0]]:
    n=len(labels)
    S=[-1 if j==-1 else 1 for j in labels]
    for trial in range(5):
        T,Z=zero(n,n),zero(n,n)
        for i,x in enumerate(labels):
            for j,y in enumerate(labels[:i+1]):
                if x*y!=-1 and trial!=1:
                    Z[i][j]=Z[j][i]=rng.uniform(-1,1)/n
                if x==y==0 and trial!=0:
                    T[i][j]=T[j][i]=rng.uniform(-1,1)/n
        M=build(labels,T,Z,0.015)
        U=build(labels,flip(T,S),flip(Z,S),0.015)
        assert distance(U,flip(M,S+S))<1e-12
        assert score(M,labels)<n/2
        eps=0.0005
        sums=sum(score(build(labels,T,Z,a),labels) for a in [-eps,eps])
        curvature=(n-sums)/(eps*eps)
        lower=2*(sqrt(2)-1)*sum(x*x for r in T for x in r)+4*sum(x*x for r in Z for x in r)
        assert curvature>=lower-1e-5 and lower>0
        count+=1
print("Saturation, reflection and centered curvature diagnostics:",count,"directions passed")

