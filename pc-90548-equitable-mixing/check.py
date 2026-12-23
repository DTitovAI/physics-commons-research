"""Deterministic integer and finite field checks of the examples. No packages."""
from itertools import combinations
from fractions import Fraction as F
assert __debug__

H=[(0,6),(0,7),(0,10),(1,3),(1,5),(1,13),(2,3),(2,5),(2,8),(3,10),(4,5),
   (4,8),(4,12),(6,8),(6,13),(7,9),(7,12),(9,11),(9,13),(10,11),(11,12)]
G=[(0,4),(1,3),(2,6),(5,7),(8,9),(8,11),(8,13),(8,15),(9,10),(9,12),(9,15),
   (10,11),(10,13),(10,14),(11,12),(11,15),(12,13),(12,14),(13,14),(14,15)]
for i,row in enumerate(['9acdf','89adf','9bdef','89abe','8abce','8bcef','8acde','9bcdf']):
    G.extend((i,int(j,16)) for j in row)

def graph(n,edges):
    assert len(set(edges))==len(edges)
    A=[[0]*n for i in range(n)]
    for i,j in edges:
        assert 0<=i<j<n
        A[i][j]=A[j][i]=1
    C={0}
    for t in range(n):
        C|={i for i,r in enumerate(A) if any(r[j] for j in C)}
    assert len(C)==n
    return A

def getpoly(A):
    # Faddeev-LeVerrier recursion. Highest degree first.
    n=len(A)
    X=[[int(i==j) for j in range(n)]for i in range(n)]
    p=[1]
    for k in range(1,n+1):
        X=[[sum(x*b for x,b in zip(r,c)) for c in zip(*X)] for r in A]
        d=-sum(X[j][j] for j in range(n))
        assert d%k==0
        p.append(d//k)
        for i in range(n):
            X[i][i]+=d//k
    assert not any(map(any,X))
    return p

def rank(R,q):
    A=[[e%q for e in r] for r in R]
    i=0
    for j in range(len(A[0])):
        t=next((k for k in range(i,len(A)) if A[k][j]),None)
        if t is None:
            continue
        A[i],A[t]=A[t],A[i]
        w=pow(A[i][j],-1,q)
        for k in range(i+1,len(A)):
            b=A[k][j]*w
            A[k]=[(x-b*y)%q for x,y in zip(A[k],A[i])]
        i+=1
    return i

def mul(u,v,p,q):
    n=len(p)-1
    a=[0]*(2*n-1)
    for i,x in enumerate(u):
        for j,y in enumerate(v):
            a[i+j]+=x*y
    for i in range(len(a)-1,n-1,-1):
        for j,f in enumerate(p[1:],1):
            a[i-j]-=a[i]*f
        a[i]=0
    return [x%q for x in a[:n]]

def certify(A):
    q=1009
    n=len(A)
    f=getpoly(A)
    fs=[getpoly([[A[i][j] for j in range(n) if j!=k] for i in range(n) if i!=k]) for k in range(n)]
    assert len(set(map(tuple,fs)))==n
    # cpp(x) = f'(x), g(x) = sum (i+1)*f_i(x), ascending in this test.
    cpp=[(i+1)*f[n-i-1] for i in range(n)]
    g=[sum((k+1)*p[n-1-i] for k,p in enumerate(fs)) for i in range(n)]
    basis=[[int(i==j)for j in range(n)] for i in range(n)]
    assert rank([mul(cpp,b,f,q)for b in basis],q)==n
    powders=[]
    for i in range(n):
        b=basis[0]
        for j in range(n-1):
            b=mul(b,g if j<i else cpp,f,q)
        powders.append(b)
    assert rank(powders,q)==n
    print('order',n,'simple, vertex and squared-column separation modulo',q,'(vertex polynomials over Z)')
    print('characteristic polynomial coefficients',f)
    return f

def value(p,z):
    a=0
    for c in p:
        a=a*z+c
    return a

def no_module(A):
    # Grow the least module containing each pair by adjoining distinguishers.
    n=len(A)
    for a,b in combinations(range(n),2):
        U={a,b}
        while True:
            v=next((i for i in range(n) if i not in U and len({A[i][j] for j in U})>1),None)
            if v is None:
                break
            U.add(v)
        assert len(U)==n

if __name__=='__main__':
    A=graph(14,H)
    assert set(map(sum,A))=={3}
    f=certify(A)
    assert value(f,3)==0 and value([c*(14-i)for i,c in enumerate(f[:-1])],3)%1009
    A=graph(16,G)
    assert all((sum(r[:8]),sum(r[8:]))==((1,5)if i<8 else(5,4))for i,r in enumerate(A))
    f=certify(A)
    assert not any(value(f,i)==0 for i in range(-9,10))
    no_module(A)
    z=[8*6-1-25,8*9-16-25]
    assert z==[22,31]
    assert F(z[1],z[0])>F(59,50)>1
    print('no proper nonsingleton module, no flat mode, slope',F(z[1],z[0]),'threshold',F(59,50))
    print('finite checks passed')
