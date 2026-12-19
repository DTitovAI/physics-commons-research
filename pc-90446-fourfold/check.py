"""Exact small coefficient test for Theorem 1 in proof.md. Standard Python.
A block is a linear combination of 1,U,V,W. All structure constants are integers.
"""
from itertools import combinations
from fractions import Fraction as Q
if not __debug__: raise RuntimeError("Enable assertions")
indices=range(4)
E=list(combinations(indices,2))
h=((1,1,1,1),(1,-1,1,-1),(1,1,-1,-1),(1,-1,-1,1))
def unit(i,s=1):return tuple(s*int(j==i) for j in indices)
zero=unit(0,0)
def total(*xs):return tuple(sum(v) for v in zip(*xs))
def scale(k,x):return tuple(k*y for y in x)
def sub(x,y):return total(x,scale(-1,y))
def prod(a,b):
    w,x,y,z=a;p,q,r,s=b
    return (w*p-x*q-y*r-z*s,w*q+x*p+y*s-z*r,w*r-x*s+y*p+z*q,w*s+x*r-y*q+z*p)
def adj(x):return (x[0],-x[1],-x[2],-x[3])
def gram(sign):
    u=[unit(0),unit(1),unit(2),unit(3,sign)]
    return [[prod(a,adj(b)) for b in u] for a in u]
def block(v):
    D=[[zero]*4 for _ in indices]
    for k,(i,j) in enumerate(E):
        D[i][j]=tuple(v[4*k:4*k+4]);D[j][i]=scale(-1,D[i][j])
    return D
def equations(s,v):
    L,R,D=gram(1),gram(s),block(v)
    M=[[total(*(total(prod(L[i][k],D[k][j]),prod(D[i][k],R[k][j])) for k in indices))
        for j in indices] for i in indices]
    for a in indices:
        yield from M[a][a]
        for b in h:
            yield from total(*(scale(b[a]*b[k],total(M[k][a],M[a][k])) for k in indices),
                *(scale(b[k]*b[l],total(prod(L[a][k],D[l][a]),prod(D[a][k],R[l][a])))
                  for k in indices for l in indices))
def kernel(s):
    cols=[list(equations(s,[int(i==k) for i in range(24)])) for k in range(24)]
    M=[list(map(Q,row)) for row in zip(*cols)]
    piv=[]
    for k in range(24):
        r=len(piv)
        ind=next((j for j in range(r,len(M)) if M[j][k]),None)
        if ind is None:continue
        M[r],M[ind]=M[ind],M[r]
        M[r]=[x/M[r][k] for x in M[r]]
        for j in range(len(M)):
            if j!=r and M[j][k]:
                M[j]=[x-M[j][k]*y for x,y in zip(M[j],M[r])]
        piv.append(k)
    for k in range(24):
        if k in piv:continue
        v=[int(i==k) for i in range(24)]
        for j,p in enumerate(piv):v[p]=-M[j][k]
        assert not any(equations(s,v))
        yield v
def test(s):
    basis=list(kernel(s))
    print("sector",s,"rank",24-len(basis),"nullity",len(basis))
    assert len(basis)==(5 if s==1 else 4)
    for v in basis:
        D=block(v)
        u=D[0][1:]
        w=[D[2][3],D[3][1],D[1][2]]
        if s==1:
            assert u==w
            assert all(x[0]==0 for x in u)
            assert sum(u[i][i+1] for i in range(3))==0
            assert all(u[i][j+1]+u[j][i+1]==0 for i,j in combinations(range(3),2))
        else:
            z=[scale(Q(1,2),total(x,y)) for x,y in zip(u,w)]
            T=prod(unit(3),z[2])
            assert z==[prod(unit(i,-1),T) for i in (1,2,3)]
    if s==-1:
        # Injectivity of Z_3 on this kernel, even for arbitrary multiplicities.
        def map3(v):
            D=block(v)
            return total(D[0][3],D[1][2])
        assert len({next(i for i,x in enumerate(map3(v)) if x) for v in basis})==4
        assert all(sum(bool(x) for x in map3(v))==1 for v in basis)
test(1);test(-1)
print("PASS. Spin multiplication and the completeness contradiction are proved in proof.md.")
