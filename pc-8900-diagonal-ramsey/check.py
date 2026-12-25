"""Exact finite tests. No inference about the asymptotic from samples."""
from fractions import Fraction as F
from random import Random

rng = Random(8900)

def matrix(r, c):
    return [[0]*c for _ in range(r)]

def dot(x, y):
    return sum(a*b for a,b in zip(x,y))

def mixed(k):
    # Span of I and all units meeting a distinguished a-dimensional space.
    # X is [I;D] and Y is [I,0]. The pivot images are I and the units
    # meeting the first a rows or columns. Normalizer entry C[p,q]=1.
    a, n = k-2, k+3
    p,q = a,a+1
    X = [[int(i==j) if i<k else rng.randint(-3,3) for j in range(k)] for i in range(n)]
    b0 = [(i,j) for i in range(k) for j in range(k) if min(i,j)<a]
    assert len(b0)+1==k*k-3
    K = []
    for i in range(a):
        for j in range(k,n):
            A=matrix(n,n)
            A[i][j]=1
            A[i][:k]=[-e for e in X[j]]
            B=matrix(n,n)
            B[j][i]=1
            K.extend([A,B])
    assert len(K)+len(b0)==n*n-(n-a)**2
    for A in K:
        assert not any(dot(row,x) for row in A[:k] for x in zip(*X))
    def dc(v,side):
        # Differentiate annihilation of each pivot, keeping all nonpivot
        # entries fixed except (q,q), determined by the identity pivot.
        C=matrix(k,k)
        for i,j in b0:
            C[j][i]= -int(i==q)*v[j] if side==0 else -v[i]*X[j][p]
        C[q][q]=-(v[q] if side==0 else dot(v,[r[p] for r in X]))-sum(C[i][i] for i in range(q))
        assert C[p][q]==0
        return C
    tests=nonzero=0
    for i in range(n):
        u=[int(t==i) for t in range(n)]
        cy=dc(u,1)[p]
        for j in range(n):
            v=[int(t==j) for t in range(n)]
            cx=[row[q] for row in dc(v,0)]
            Xcx=[dot(row,cx) for row in X]
            for A in K:
                terms=[A[i][j],dot(A[i],Xcx),dot(cy,[row[j] for row in A[:k]])]
                assert sum(terms)==0
                tests+=1
                nonzero+=int(terms[0]!=0)
    return tests,nonzero

def variance(B):
    k=len(B)
    return sum(x*x for row in B for x in row)-F(sum(B[i][i] for i in range(k))**2,k)

def rotations(k):
    # At rational t: use (1-t) on off-diagonal squared magnitudes.
    B=matrix(k,k)
    for i in range(k):
        for j in range(i+1):
            B[i][j]=B[j][i]=rng.randrange(-8,9)
    h=rng.randrange(-8,9)
    def f(i,t):
        D=[r[:] for r in B]
        D[i][i]+=t*(h-B[i][i])
        return variance(D)-2*t*sum(x*x for j,x in enumerate(B[i]) if i!=j)
    # Exact forward difference for a quadratic at 0 with step 1/2.
    assert sum(4*f(i,F(1,2))-3*f(i,0)-f(i,1) for i in range(k))==-2*variance(B)

if __name__=='__main__':
    rows=[mixed(k) for k in range(3,10)]
    print('Mixed coefficient tests:',sum(t for t,z in rows),'with nonzero leading term:',sum(z for t,z in rows))
    for k in range(2,22):
        for _ in range(8):
            rotations(k)
        assert k**3+k-1-2*(k-1)==k*(k**2-1)+1
    print('Exact summed rotation derivatives: 160 passed')
