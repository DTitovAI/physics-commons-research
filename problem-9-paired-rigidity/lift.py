"""Ternary coordinate translations followed by a last-site lift. t^2=t-1."""
import itertools as it
from collections import Counter
from build import build,state
import json
def mul(z,w):
    a,b=z;c,d=w
    return a*c-b*d,a*d+b*c+b*c
def tp(z,j=1):
    for _ in range(j%6):z=(-z[1],z[0]+z[1])
    return z
def tau(z):return z[0]+z[1],-z[1]
def plus(z,w):return z[0]+w[0],z[1]+w[1]
def first():
    assert all(d==1 for a,b,d in build())
    return {tuple(map(int,a)):b for a,b,d in build()}
def trans(X,z,p=None):
    Y={}
    for a,b in X.items():
        if p is not None:a=tuple(a[i] for i in p)
        out=[];k=0
        for r,s in zip(a,z):
            for _ in range(s):
                k+=2+(3 if r!=0 else 0)
                r=(r+1)%3
            out.append(r)
        Y[tuple(out)]=tp(b,k)
    return Y
def lift(X,Y):
    Z={}
    for a,b in X.items():
        Z[a+((2 if a in Y and b==tp(Y[a]) else 0),)]=b
    for a,b in Y.items():
        if a+(2,) not in Z:Z[a+(1,)]=tp(b)
    return Z
def check(X):
    n=len(next(iter(X)))
    for h in it.product([0,1],repeat=n):
        a=b=0
        for w,(c,d) in X.items():
            if all(u==v or u==2 for u,v in zip(w,h)):a+=c;b+=d
        assert (a,b)==tp((1,0),sum(h))
def stats(X):
    u=Counter(tp(b,sum((0,4,5)[y] for y in a)-4*len(a)) for a,b in X.items())
    print('sites',len(next(iter(X))),'cost',len(X),'weights',dict(u))
def more(X):
    n=len(next(iter(X)))
    best=2*len(X)
    groups=Counter()
    for z in it.product(range(3),repeat=n):
        Y=trans(X,z)
        size=len(lift(X,Y))
        groups[size]+=1
        if size<best:best=size;w=z
    print('translations',groups,'best',best,w)
    Z=lift(X,trans(X,w))
    check(Z)
    return Z
if __name__=='__main__':
    X=first();check(X);stats(X)
    for _ in range(3):
        X=more(X);stats(X)

