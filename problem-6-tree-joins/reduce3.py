"""Postselection onto a two-qubit logical space on three qubits."""
from algebra3 import *
from itertools import combinations
def frame(p):
    # Put two canonical X,Z pairs in the centralizer modulo p.
    C=[q for q in range(1,64) if q!=p and F[p][q]%2==0]
    def pair(L):return next((i,j)for i,j in combinations(L,2)if F[i][j]%2)
    i,j=pair(C);k,l=pair([q for q in C if F[q][i]%2==F[q][j]%2==0])
    def block(m,n):return [(0,1),(m,1),(n,1),(m^n,F[m][n]-2)]
    M=[(x^y,e*f*(1-F[x][y]))for x,e in block(i,j)for y,f in block(k,l)]
    assert len({x for x,s in M}|{x^p for x,s in M})==32
    return M
def project(u,p,s):
    return [scl(e,add(u[x],scl(s*(1-F[p][x]),u[p^x])))for x,e in frame(p)]
def single(i,j):
    if i*j==0 or i==j:return 0
    return 1 if (i,j) in ((1,3),(3,2),(2,1))else 3
def pf(i,j):return (single(i//4,j//4)+single(i%4,j%4))%4
def paircols():
    r=set()
    for i,j in combinations(range(1,16),2):
        if not pf(i,j)%2 or j>i^j:continue
        v=[0,i,j,i^j];w=[x for x in range(16)if pf(i,x)%2==pf(j,x)%2==0]
        if min(v[1:])>w[1]:continue
        assert len(w)==4 and pf(w[1],w[2])%2
        choices=[[1]+[e*int(k==h)for k in range(3)]for e in (-1,1)for h in range(3)]
        choices.extend([[1]+list(d)for d in product((-2,2),repeat=3)])
        for a,b in product(choices,repeat=2):
            z=[0]*16
            for x,k in zip(v,a):
                for y,l in zip(w,b):
                    if k*l:z[x^y]=(1-pf(x,y))*(1 if k*l>0 else -1)*(abs(k)+abs(l)-1)
            r.add(tuple(z))
    assert len(r)==940
    return sorted(r)
def projected(tree):
    for path in [[]]+tree['nodes']:
        u=state(path)
        for p,s in product(range(1,64),(1,-1)):
            v=project(u,p,s)
            assert sign(v[0])>0
            yield v
