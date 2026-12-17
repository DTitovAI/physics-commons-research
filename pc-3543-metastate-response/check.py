"""Exact finite tests of identifiability and binned cocycles. No simulation of an infinite glass."""
from fractions import Fraction as Q
from itertools import product

def tilted(p,u):
    return u*p/(1-p+u*p)

def ambiguity():
    a,b=Q(1,4),Q(3,4)
    p=(a+b)/2
    assert (tilted(a,1)+tilted(b,1))/2==tilted(p,1)
    assert (tilted(a,3)+tilted(b,3))/2==Q(7,10)
    assert tilted(p,3)==Q(3,4)
    print('equal reference mean',p,'tilted means',Q(7,10),Q(3,4))

def characters(n,even):
    configs=list(product((-1,1),repeat=n))
    if even: configs=[v for v in configs if v[0]==1]
    masks=[s for s in product((0,1),repeat=n) if not even or sum(s)%2==0]
    assert len(configs)==len(masks)
    def walsh(v,s):
        r=1
        for i,t in enumerate(s):
            if t: r*=v[i]
        return r
    rows=[[walsh(v,s) for v in configs] for s in masks]
    assert all(sum(a*b for a,b in zip(x,y))==len(x)*(i==j)
               for i,x in enumerate(rows) for j,y in enumerate(rows))
    print('sites',n,'flip quotient',even,'orthogonal coordinates',len(rows))

def partition(r,x,y):
    # A positive pair table with correlation r in two sign fields.
    return sum((1+r*s*t)*3**int(x==s)*3**int(y==t)/4
               for s,t in product((-1,1),repeat=2))

def edge_test():
    r=Q(1,2)
    for x,y in product((-1,1),repeat=2):
        assert partition(r,x,y)/partition(-r,x,y)==Q(9,7)**(x*y)
    # Exponent in units of log(9/7). Each edge contributes sign_i*sign_(i+1).
    def potential(w):
        return sum(a*b for a,b in zip(w,w[1:]))
    def response(u,v): return potential(v)-potential(u)
    bits=(-1,1)
    for n in range(2,8):
        cells=list(product(bits,repeat=n))
        def g(u,k):
            return Q(sum(response(u,b+u[k:]) for b in product(bits,repeat=k)),2**k)
        # Exact conditioning over the unobserved cells and independent replacement.
        def G(u,k):
            return Q(sum(g(u[:k]+b,k) for b in product(bits,repeat=n-k)),2**(n-k))
        v=0
        for u in cells:
            H=[G(u,k) for k in range(n+1)]
            assert H[:2]==[0,0]
            assert all(H[k]==-potential(u[:k]) for k in range(n+1))
            assert all(H[k+1]-H[k]==-u[k-1]*u[k] for k in range(1,n))
            v+=H[-1]**2
        assert v/len(cells)==n-1
        print('anchors',n,'one-cell projection 0','full variance',v/len(cells))
    # Distinct mean functions can be invisible to every singleton projection.
    assert sum(x for x in bits)==0

if __name__=='__main__':
    ambiguity()
    characters(6,False)
    characters(6,True)
    edge_test()
