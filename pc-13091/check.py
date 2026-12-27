"""Exact graph tests over Q. Python 3, standard library."""
from fractions import Fraction as F
from itertools import combinations
from collections import deque

I=(1,0,0,1)
Z=(1,0,0,-1)
X=(0,1,1,0)
O=(0,0,0,0)

def adj(a):
    return a[3],-a[1],-a[2],a[0]

def mul(a,b):
    return tuple(a[2*i]*b[j]+a[2*i+1]*b[2+j] for i in range(2) for j in range(2))

def det(a):
    return a[0]*a[3]-a[1]*a[2]

def rank(rows):
    basis={}
    for row in rows:
        z=list(map(F,row))
        for j in range(len(z)):
            if not z[j]:
                continue
            if j not in basis:
                basis[j]=[v/z[j] for v in z]
                break
            z=[x-z[j]*y for x,y in zip(z,basis[j])]
    return len(basis)

def nullity(m,edges):
    cols=[]
    for i,j in edges:
        c=[0]*(2*m)
        c[i],c[j]=1,-1
        c[i+m],c[j+m]=j,-i
        cols.append(c)
    return len(cols)-rank(cols)

def graph(m,core):
    # Central vertex 0. Extra edges 12 and 34 (bow), or a complete core.
    edges={(0,j):I for j in range(1,m)}
    if core==0:
        edges[1,2]=Z
        edges[3,4]=X
    else:
        for j,k in combinations(range(1,core),2):
            edges[j,k]=I
        edges[1,2]=Z
        edges[1,3]=X
    return edges

def leading(m,edges):
    inbound=[{} for _ in range(m)]
    for (j,k),a in edges.items():
        inbound[j][k]=a
        inbound[k][j]=adj(a)
    for i in range(m):
        d={i:0}
        q=deque([i])
        while q:
            j=q.popleft()
            for k in inbound[j]:
                if k not in d:
                    d[k]=1+d[j]
                    q.append(k)
        assert len(d)==m
        D={i:I}
        for j in sorted(d,key=d.get)[1:]:
            terms=[mul(a,D[k]) for k,a in inbound[j].items() if d[k]+1==d[j]]
            D[j]=tuple(sum(col)*F(1,i-j) for col in zip(*terms))
        yield D

if __name__=='__main__':
    assert __debug__
    assert rank([I,X,Z,mul(X,Z)])==4
    for m in (5,17,22,35):
        for core,h in ((0,0),(4,1),(5,3)):
            edges=graph(m,core)
            dim=nullity(m,edges)
            good=sum(det(v)!=0 for D in leading(m,edges) for v in D.values())
            assert dim==h and good==m*m
            print('n',2*m,'core',core,'skew nullity',dim,'invertible leading blocks',good)
    # A cycle with destructively interfering shortest paths for i=0 to j=3.
    E={(0,1):I,(0,2):I,(1,3):I,(2,3):tuple(-2*v for v in I)}
    assert next(leading(4,E))[3]==O
    print('Cancellation test: leading block 3,0 is zero as expected.')

    # Exact dense obstruction, m=6. Build two alternating forms u v^T - v u^T.
    m=6
    u=[1,-2,1,0,0,0]
    def stress(b):
        v=[b-1,-b,0,0,0,0]
        v[b]=1
        return [[u[i]*v[j]-v[i]*u[j] for j in range(m)] for i in range(m)]
    H,K=stress(3),stress(4)
    for h in (H,K):
        assert all(sum(row)==sum(j*v for j,v in enumerate(row))==0 for row in h)
    s=F(1,100)
    L=[[(m-1+(i>0)+(i<m-1) if i==j else -1-(abs(i-j)==1)) for j in range(m)] for i in range(m)]
    def block(i,j):
        return tuple(L[i][j]*x+s*(H[i][j]*y+K[i][j]*z) for x,y,z in zip(I,Z,X))
    for i in range(m):
        blocks=[block(i,j) for j in range(m)]
        assert all(adj(block(i,j))==block(j,i) for j in range(m))
        assert tuple(map(sum,zip(*blocks)))==O
        assert tuple(sum(j*x for j,x in enumerate(c)) for c in zip(*blocks))==tuple(x*sum(j*w for j,w in enumerate(L[i])) for x in I)
    assert rank([I,block(0,3),block(0,4),mul(block(0,3),block(0,4))])==4
    assert all(block(5,j)==tuple(L[5][j]*x for x in I) and L[5][j]!=0 for j in range(5))
    # Check the zero cluster only. The general small-s proof is analytic.
    N=2*m
    B=[[block(i//2,j//2)[2*(i%2)+j%2] for j in range(N)] for i in range(N)]
    def apply(v):
        return [sum(x*y for x,y in zip(row,v)) for row in B]
    def value(j):
        v=[int(i==j) for i in range(N)]
        for _ in range(m):
            v=apply(v)
        return v
    assert rank([value(j) for j in range(N)])==N-2
    print('Dense obstruction n=12: constant branch, rank(B^6)=10, both moments vanish on stresses, corner algebra dimension 4.')
