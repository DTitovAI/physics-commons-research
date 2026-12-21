"""Deterministic exact tests. No nonstandard dependencies.
Reduce rational unitary examples over Q(i) modulo a prime over 65537.
"""
from itertools import product, permutations
from random import Random
P=65537
I=256
assert (I*I+1)%P==0

def inv(x):
    assert x%P
    return pow(x,-1,P)

def eye(d):
    return [[int(i==j) for j in range(d)] for i in range(d)]

def mul(A,B):
    cols=list(zip(*B))
    return [[sum(x*y for x,y in zip(row,col))%P for col in cols] for row in A]

def trprod(A,B):
    return sum(x*y for a,b in zip(A,zip(*B)) for x,y in zip(a,b))%P

def rank(m):
    rows=[list(r) for r in m]
    h=0
    for j in range(len(rows[0])):
        i=next((i for i in range(h,len(rows)) if rows[i][j]%P),None)
        if i is None:
            continue
        rows[i],rows[h]=rows[h],rows[i]
        z=inv(rows[h][j])
        rows[h]=[x*z%P for x in rows[h]]
        for i in range(h+1,len(rows)):
            a=rows[i][j]
            rows[i]=[(x-a*y)%P for x,y in zip(rows[i],rows[h])]
        h+=1
    return h

def example(d,rng):
    U,V=eye(d),eye(d)
    for rep in range(2):
        for i in range(d):
            for j in range(i+1,d):
                x=rng.randint(1,50)
                a=(1-x*x)*inv(1+x*x)%P
                b=2*x*inv(1+x*x)%P
                t=rng.randint(1,50)
                phase=(1+I*t)*inv(1-I*t)%P
                g,h=eye(d),eye(d)
                g[i][i]=a
                g[i][j]=b
                g[j][i]=-b*phase%P
                g[j][j]=a*phase%P
                h[i][i]=a
                h[j][i]=b
                h[i][j]=-b*inv(phase)%P
                h[j][j]=a*inv(phase)%P
                U,V=mul(g,U),mul(V,h)
    assert mul(U,V)==eye(d)
    return U,V

def powers(S):
    d=len(S)
    ans=[eye(d)]
    for _ in range(1,d):
        ans.append(mul(S,ans[-1]))
    assert rank([sum(A,[]) for A in ans])==d
    return ans

def path(d):
    rng=Random(20261221+d)
    pairs=[example(d,rng) for _ in range(d)]
    U,V=zip(*pairs)
    edges={(i,j):powers(mul(U[i],V[j])) for i,j in permutations(range(d),2)}
    count=0
    for i,k,j in permutations(range(d),3):
        xs=edges[i,k]
        zs=edges[k,j]
        S,T=xs[1],zs[1]
        A=mul(U[i],V[j])
        B=mul(U[k],mul(mul(V[j],U[i]),V[k]))
        assert A==mul(S,T) and B==mul(T,S)
        # Cyclic traces: tr(X B Z) - tr(X Z A)
        bz=[mul(B,Z) for Z in zs]
        za=[mul(Z,A) for Z in zs]
        M=[[(trprod(X,H)-trprod(X,J))%P for H,J in zip(bz,za)] for X in xs]
        assert all(not M[a][b] for a,b in product(range(d),repeat=2) if min(a,b)<2)
        assert rank(M)==d-2
        # Compute the two mixed terms also in physical blocks.
        X,Z=xs[-1],zs[-1]
        L=mul(X,U[k])
        R=mul(V[k],Z)
        assert (trprod(mul(V[j],U[i]),mul(R,L))-trprod(A,mul(L,R)))%P==M[-1][-1]
        count+=1
    print("d",d,"simple relative spectra",len(edges),"full path pairings",count,"rank",d-2)

def small():
    for p in range(1,9):
        t=max(sum(v) for v in product(range(p+1),repeat=3)
              if all(v[i]+v[(i+1)%3]<=p for i in range(3)))
        assert t==3*p//2
    # Independent exhaustive directed-edge count for qutrits.
    edges=list(permutations(range(3),2))
    best=0
    for bits in product(range(2),repeat=6):
        x=dict(zip(edges,bits))
        if all(x[i,k]+x[k,j]<=1 for i,k,j in permutations(range(3))):
            best=max(best,sum(bits))
    assert best==2
    for d in (3,4,5,6,7):
        p=d-2
        base=d**3+2*d*(d-1)
        lower=base+2*(d//2)*p
        upper=base+d*(d-1)*(3*p//2)//3
        env=(2*d-1)*d*d
        assert lower<=upper and 2*(env-upper)>=d*(d-1)*p
        assert len({2**i-2**j for i,j in permutations(range(d),2)})==d*(d-1)
        print("d",d,"lower",lower,"upper",upper,"first order",env)

if __name__=='__main__':
    for d in range(3,8):
        path(d)
    small()
