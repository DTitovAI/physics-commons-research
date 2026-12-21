"""Finite rational examples for section 6, Python standard library."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product

def add(row,p,x):
    row[p]=row.get(p,0)+x
    if not row[p]:del row[p]

# Keys (row, column, power of z). Letters 0,+,- have indices 0,1,2.
I={(0,0,0):1,(1,1,0):1}
A=[I,{(0,0,1):1,(1,1,1):1,(0,1,0):1},{(1,0,0):1}]

def mul(F,G):
    H={}
    for (a,b,n),x in F.items():
        for (c,d,m),y in G.items():
            if c==b:add(H,(a,d,n+m),x*y)
    return H

@lru_cache(None)
def word(v):
    return mul(word(v[:-1]),A[v[-1]]) if v else I

def basis(vectors):
    B={}
    for w in vectors:
        row=w.copy()
        while row:
            k=max(row)
            if k not in B:
                B[k]={p:Q(x,row[k]) for p,x in row.items()}
                break
            t=row[k]
            for p,x in B[k].items():add(row,p,-t*x)
    return list(B.values())

def unit(a,b,n):return {(a,b,n):1}
def scalar(n):return {(a,a,n):1 for a in range(2)}

def rows(n):
    if n==1:return A
    return ([word((1,)*n),word((1,)*(n-1))]+
        [unit(1,0,k) for k in range(n)]+
        [unit(a,a,k) for a in range(2) for k in range(n-1)]+
        [unit(0,1,k) for k in range(n-2)])

def row_tests(n):
    W=basis(word(v) for v in product(range(3),repeat=n))
    assert len(W)==len(rows(n))==len(basis(W+rows(n)))
    assert len(basis(W+[scalar(n)]))==len(W)+1
    top=[unit(a,b,n) for a in range(2) for b in range(2)]
    assert len(basis(W+top))==len(W)+4
    # Preimage of R_(n+m) under right multiplication by B^m.
    for m in [1,2,4]:
        G=[mul(unit(a,b,k),word((1,)*m)) for a,b,k in product(range(2),range(2),range(n+1))]
        U=rows(n+m)
        assert len(basis(G))==len(G)
        assert len(basis(U+G))==len(U)+len(G)-len(W)
        assert len(basis(U+[mul(h,word((1,)*m)) for h in W]))==len(U)
    for k in range(max(1,n-1)):
        assert len(basis(W+[scalar(k)]))==len(W)
    print("width",n,"row dimension",len(W),"pure top dimension 0, stripped increments 1,2,4 OK")

def trace(w):
    a={}
    for (i,j,k),v in word(w).items():
        if i==j:add(a,k,v)
    return a

def ring(L):
    # The imaginary coefficient of i(|0t><t0| - |t0><0t|).
    seen=set()
    nonzero_local=False
    for w in product(range(3),repeat=L):
        t=trace(w)
        seen.update(t)
        assert all(q==w.count(1)-w.count(2) for q in t)
        total={}
        for i in range(L):
            j=(i+1)%L
            sign=int(w[i]==0)-int(w[j]==0)
            if not sign:continue
            u=list(w)
            u[i],u[j]=u[j],u[i]
            val=trace(tuple(u))
            assert val==t
            nonzero_local|=bool(val)
            for q,v in val.items():add(total,q,sign*v)
        assert not total
    assert seen==set(range(L+1)) and nonzero_local
    print("L",L,"all charge rungs, nonzero single insertion and zero summed current OK")

if __name__=="__main__":
    for n in range(1,9):row_tests(n)
    for L in range(3,9):ring(L)
