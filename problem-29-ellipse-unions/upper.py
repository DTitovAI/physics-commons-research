"""Exact verification of trial domains and polynomial subspaces, Python 3.9+."""
from collections import defaultdict
from pathlib import Path
from fractions import Fraction as Q
from math import comb,lcm
from functools import lru_cache
import json

PI_UP=Q(314159266,100000000)
def positive(B,depth=0):
    # Bernstein coefficients on the current interval.
    if min(B)>0:return 1
    assert depth<32 and B[0]>0 and B[-1]>0
    l,r=[B[0]],[B[-1]]
    while len(B)>1:
        B=[(a+b)/2 for a,b in zip(B,B[1:])]
        l.append(B[0]);r.append(B[-1])
    return positive(l,depth+1)+positive(r[::-1],depth+1)
def univalent(c):
    # Chebyshev recurrence in u=(1+cos(theta))/2.
    L=len(c)-1
    f=[0]*(L+1)
    a,b=[],[1]
    for v in c:
        h=[0]*(len(b)+1)
        for j,x in enumerate(b):
            f[j]+=v*x
            h[j]-=2*x
            h[j+1]+=4*x
        for j,x in enumerate(a):h[j]-=x
        if not a:h=[-1,2]
        a,b=b,h
    return positive([sum(Q(f[j]*comb(i,j),comb(L,j)) for j in range(i+1)) for i in range(L+1)])
@lru_cache(None)
def disk(n,m):
    return [((n+m)//2-i,(n-m)//2-i,(-1)**i*comb(n-i,i)*comb(n-2*i,(n-m)//2-i)) for i in range((n-abs(m))//2+1)]
def expand(vec,c,p):
    f=defaultdict(int)
    for (n,m),x in vec.items():
        for l,v in ((n,x),(n+2,-x)):
            for a,b,y in disk(l,m):f[a,b]+=v*y
    out=defaultdict(lambda:defaultdict(int))
    for (a,b),x in f.items():
        for j,t in enumerate(c):
            if t:out[a-b+j*p][b]+=t*x
    return {m:list(row.items()) for m,row in out.items()}
def mass(f,g,H):
    return sum(x*y*H[i+j+m+1] for m in f.keys()&g.keys() for i,x in f[m] for j,y in g[m])
def energy(f,g):
    return sum((4*n+8)*x*g.get((n,m),0) for (n,m),x in f.items())
def posdef(G):
    # Positive pivots in the fraction-free symmetric elimination.
    prev=1
    for i in range(len(G)):
        v=G[i][i]
        assert v>0
        for j in range(i+1,len(G)):
            for k in range(j,len(G)):
                G[j][k],r=divmod(G[j][k]*v-G[i][j]*G[i][k],prev)
                assert r==0
        prev=v
def verify(item):
    k,p,d,T,c,V=item
    assert len(V)==k and p>=1 and all(type(t)==int for t in c)
    boxes=univalent(c)
    q=sum(Q(a*a,1+j*p) for j,a in enumerate(c))
    h=d+3+p*(len(c)-1)
    R=lcm(*range(1,h+1))
    H=[0]+[R//i for i in range(1,h+1)]
    basis=[]
    for r,arr in V:
        I=[(n,m) for n in range(d+1) for m in range(-n,n+1,2) if m%p==r]
        assert len(I)==len(arr) and all(type(t)==int for t in arr)
        basis.append({i:t for i,t in zip(I,arr) if t})
    Y=[expand(v,c,p) for v in basis]
    b=PI_UP*q*R/Q(T)
    G=[[0]*k for _ in range(k)]
    for i in range(k):
        for j in range(i,k):
            G[i][j]=b.denominator*mass(Y[i],Y[j],H)-b.numerator*energy(basis[i],basis[j])
    posdef(G)
    print('k',k,'upper',T,'degree',d,'positive Bernstein intervals',boxes,'positive pivots',k,flush=True)
    return k,Q(T)
def main():
    U=dict(verify(item) for item in json.loads(Path(__file__).with_name('witness.json').read_text()))
    assert U[1]<Q('18.169') and U[3]<Q('46.13')
    U[16]=U[1]+U[15]
    U[20]=2*U[10]
    for k,v in zip([9,13,15,16,20],[138,193,219,232,Q('286.5')]):
        assert U[k]<v
        print(k,'upper',U[k],'class lower',v,'gap',v-U[k])
if __name__=='__main__':main()
