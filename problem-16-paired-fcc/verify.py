"""Exact checks of a periodic stress. Run with Python 3, no dependencies."""
from itertools import product, combinations
from fractions import Fraction as F
from math import pi, sqrt

O = (0,0,0)
E = [O,(1,0,0),(0,1,0),(0,0,1)]
def plus(x,y): return tuple(a+b for a,b in zip(x,y))
def sub(x,y): return tuple(a-b for a,b in zip(x,y))
def bits(x): return tuple(a%2 for a in x)
def base(x): return bits(x) in E
def height(x,i,m): return (x[i]+m)%(2*m)-m
def full(x,i,m): return abs(height(x,i,m))<=1
def occupied(x,m): return base(x) or any(full(x,i,m) for i in range(3))
D = [sub(a,b) for a,b in combinations(E,2)]
def cart(x): return tuple(sum(x)-a for a in x)
assert all(sum(a*a for a in cart(d))==2 for d in D)
def one(x,y,i,m):
    # Returns 48 times the weight in the i-th stack.
    if not all(base(p) or full(p,i,m) for p in (x,y)): return 0
    h=height(x,i,m)
    d=sub(y,x)
    if d[i]:
        if full(x,i,m) and full(y,i,m): return 12
        if full(x,i,m) or full(y,i,m):
            return 12 if base(x) and base(y) else 18
        return 48
    if abs(h)>2: return 48
    if h==0: return 8
    r=1 if h>0 else -1
    # In-plane labels at either face, indexed by the lateral unit vectors.
    t=[a for a in E if not a[i]]
    c=tuple(0 if j==i else 1 for j in range(3))
    def label(p):
        b=tuple(0 if j==i else p[j]%2 for j in range(3))
        return b if abs(h)==2 else bits(plus(b,c))
    u,v=label(x),label(y)
    if u not in t or v not in t:
        assert abs(h)==1
        return 8
    eps=1 if d==sub(v,u) else -1
    assert d in (sub(v,u),sub(u,v))
    return (48-9*r*eps) if abs(h)==2 else (8+3*r*eps)
def N(m): return 8*m**3-(m-2)**2*(4*m-5)
def check(m):
    totals=[0]*6
    n=active=ignored=0
    for x in product(range(2*m),repeat=3):
        if not occupied(x,m): continue
        n+=1
        forces=[[0,0,0] for _ in range(3)]
        for j,d in enumerate(D):
            for sign in (1,-1):
                y=plus(x,d) if sign>0 else sub(x,d)
                if not occupied(y,m): continue
                w=0
                for i in range(3):
                    a=one(x,y,i,m)
                    assert a==one(y,x,i,m) and a>=0
                    assert (a>0)==all(base(z) or full(z,i,m) for z in (x,y))
                    for k in range(3): forces[i][k]+=a*sign*d[k]
                    w+=a
                if sign>0:
                    totals[j]+=w
                    active+=int(w>0)
                    ignored+=int(w==0)
        assert forces==[[0,0,0]]*3,(x,forces)
    assert n==N(m)
    assert totals==[3*48*2*m**3]*6,totals
    print('period',2*m,'spheres',n,'positive edges',active,'unused contacts',ignored,'per direction',totals[0])
if __name__=='__main__':
    for m in (3,4,5): check(m)
    for m in (3,16,512,1024,10000):
        print('m',m,'N',N(m),'fraction of fcc',F(N(m),8*m**3),'density %.10f'%(pi/(3*sqrt(2))*N(m)/(8*m**3)))
    print('limit %.10f'%(pi/(6*sqrt(2))))
