"""Paired-cut formula over the rationals. Python 3.9+, standard library."""
from itertools import product
from functools import lru_cache
from fractions import Fraction as Q
import sys

def axpy(y,x,a=1):
    if not a:return
    for k,v in x.items():
        z=y.get(k,0)+a*v
        if z:y[k]=z
        else:y.pop(k,None)

class Rank:
    def __init__(self):
        self.rows={}
    def add(self,v):
        while v:
            j=min(v)
            if j not in self.rows:
                a=v[j]
                self.rows[j]={k:Q(c,a) for k,c in v.items()}
                return
            axpy(v,self.rows[j],-v[j])
    def extend(self,V):
        for v in V:self.add(dict(v))
    def __len__(self):
        return len(self.rows)

# Virtual diagonal similarity of the usual sqrt(2),-sqrt(2) conventions.
# A row maps (left index, right index, exponent) to an integer.
def letters(i):
    return [{(0,1,0):2,(1,0,1):(-1)**(i+1)},
            {(0,0,0):-1,(1,1,0):1},{(1,0,0):-1}]

@lru_cache(None)
def words(j):
    return tuple(product(range(3),repeat=j))

@lru_cache(None)
def A(i,w):
    if not w:return {(0,0,0):1,(1,1,0):1}
    y={}
    for (a,b,e),x in letters(i)[w[0]].items():
        for (c,d,f),z in A(1-i,w[1:]).items():
            if b==c:axpy(y,{(a,d,e+f):x*z})
    return y

def lift(j,i,W): # Maps w to a symbolic polynomial matrix with linear coefficients.
    V={}
    for w in words(j):
        u={}
        for a,b,m in product(range(2),range(2),range(j+2)):
            u[a,b,m]={len(W):1}
            W.append((i,w,a,b,m))
        V[w]=u
    return V

def insert(i,j,X,side):
    # side = 0 interior, 1 left cap, 2 right cap. Site 1 has parity 0.
    W={}
    for w in words(j+1):
        z={}
        if side!=1:
            for (a,b,e),row in X[i][w[:-1]].items():
                for (c,d,f),u in letters((i+j)%2)[w[-1]].items():
                    if b==c:axpy(z.setdefault((a,d,e+f),{}),row,u)
        if side!=2:
            for (a,b,e),u in letters(i)[w[0]].items():
                for (c,d,f),row in X[1-i][w[1:]].items():
                    if b==c:axpy(z.setdefault((a,d,e+f),{}),row,-u)
        W[w]=z
    return W

def constraints(i,Y,sign,side=0):
    # Y = h A, h real symmetric (+1) or real skew (-1), the latter times i.
    # First enforce every row dependency, then the compression pairing.
    allowed=lambda p:(side!=1 or p[0]==0) and (side!=2 or p[1]==1)
    T={w:{k:v for k,v in A(i,w).items() if allowed(k)} for w in Y}
    basis=Rank()
    basis.extend(T.values())
    gram={}
    for w in Y:
        y={k:dict(v) for k,v in Y[w].items() if v and allowed(k)}
        for q,u in T[w].items():
            for p,row in y.items():
                axpy(gram.setdefault((q,p),{}),row,u)
                axpy(gram.setdefault((p,q),{}),row,-u*sign)
        while y:
            p=min(y)
            v=y.pop(p)
            if not v:continue
            if p not in basis.rows:
                yield v
            else:
                for k,a in basis.rows[p].items():
                    if k!=p:axpy(y.setdefault(k,{}),v,-a)
    yield from (v for v in gram.values() if v)

def count(r,mode,sign):
    j=r-1
    variables=[]
    X=[lift(j,i,variables) for i in (0,1)]
    rank=Rank()
    for i in (0,1):
        rank.extend(constraints(i,insert(i,j,X,0),sign))
    if mode!='ring':
        rank.extend(constraints(0,insert(0,j,X,1),sign,1))
        rank.extend(constraints((mode-r)%2,insert((mode-r)%2,j,X,2),sign,2))
    old=len(rank)
    for i in (0,1):rank.extend(constraints(i,X[i],sign))
    gauge=(r-((j+1)//2)+int(sign==-1)) if mode=='ring' else 0
    return len(rank)-old-gauge

def table(r):
    rows=[]
    for mode in ('ring',0,1):
        v=[count(r,mode,s) for s in (1,-1)]
        assert min(v)>=0
        rows.append((sum(v),v))
    print("r",r,"ring, open even, open odd (total, [real, imaginary])",*rows,flush=True)
    return tuple(t for t,v in rows)

if __name__=='__main__':
    for r in range(1,1+(int(sys.argv[1]) if len(sys.argv)>1 else 5)):
        table(r)
