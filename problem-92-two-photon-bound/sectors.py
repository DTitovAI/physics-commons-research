"""Deterministic complex numerical checks of the norm budgets.
No sampling of successful gates. The analytic proof is in proof.md.
"""
import random
from itertools import combinations_with_replacement
import math
rng=random.Random(9217)
if not __debug__:raise RuntimeError("Assertions required")
def sq(u):
    return sum(abs(x)**2 for x in u)
def inner(u,v):
    return sum(x.conjugate()*y for x,y in zip(u,v))
def mv(A,x):
    return [sum(q*r.conjugate() for q,r in zip(row,x)) for row in A]
def rn():
    return complex(rng.gauss(0,1),rng.gauss(0,1))
def ortho(seed,cols):
    v=list(seed)
    for _ in range(2):
        for w in cols:
            s=inner(w,v)
            v=[x-s*y for x,y in zip(v,w)]
    t=math.sqrt(sq(v))
    return [x/t for x in v]
def fock(a,b):
    return [(a[i]*b[j]+a[j]*b[i])/(math.sqrt(2) if i==j else 1)
            for i,j in combinations_with_replacement(range(len(a)),2)]
def norm(A):return sum(map(sq,A))
err=0
def check(x,y):
    global err
    err=max(err,abs(x-y))
    assert abs(x-y)<1e-10
counts=[0,0]
for rep in range(100):
    # One dark column in A. Two orthogonal B columns supported off R.
    n=12
    e=[1]+[0]*(n-1)
    scale=3 if rep%2 else .1
    b=ortho([0,0]+[rn() for j in range(n-2)],[])
    g=ortho([0,0]+[rn() for j in range(n-2)],[b])
    a=ortho([0]+[scale*rn() for j in range(3)]+[rn() for j in range(n-4)],[b,g])
    data=[e,a,b,g]
    vectors=data.copy()
    for _ in range(5):
        vectors.append(ortho([rn() for j in range(n)],vectors))
    for i,u in enumerate(vectors):
        for j,v in enumerate(vectors):check(inner(u,v),int(i==j))
    # Ancilla as symmetric matrix S such that the polynomial is z^T S z / 2.
    M=[[0j]*n for j in range(n)]
    for v in vectors[4:]:
        t=rn()
        for j in range(n):
            for k in range(n):M[j][k]+=t*v[j]*v[k]
    s=math.sqrt(norm(M)/2)
    M=[[x/s for x in r] for r in M]
    Z=[r[4:] for r in M[:4]]
    C=[r[:4] for r in M[:4]]
    for v in data:
        check(sq(mv(M,v)),0)
        x,f=v[:4],v[4:]
        for k,row in enumerate(Z):
            check(sq(fock(row,f)),sq(row)*sq(f)+abs(mv(C,x)[k])**2)
    f=a[4:]
    L=sq(a[:4])
    c=1-L
    u=sq(a[2:4])
    t=sum(sq(w[:4]) for w in [b,g])
    w=sum(abs(inner(a[:4],v[:4]))**2 for v in [b,g])
    E=[sq(fock(f,v[4:])) for v in [b,g]]
    check(sum(E),c*(2-t)+w)
    assert w<=c*u/(c+u)+1e-10
    if L>=.5:
        counts[1]+=1
        assert sum(E)<=1+1e-10
    else:
        counts[0]+=1
        assert (1-u)/(2*c)*sum(E)+u<=1+1e-10
        assert max(E)+u<=1+1e-10
    Zt=norm(Z[2:])
    Ctt=norm([r[2:] for r in C[2:]])/2
    for v in [b,g]:
        assert sum(sq(fock(v[4:],row)) for row in Z[2:])<=Zt+Ctt+1e-10
assert min(counts)>10
print('Complex norm tests passed, below and above half',counts,'residual below 1e-10')
