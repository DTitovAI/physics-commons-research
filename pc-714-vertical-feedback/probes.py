"""Exact tests of the masked observations in design.md, independent of FFT code."""
from fractions import Fraction as F
from itertools import product
from collections import Counter

assert __debug__

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mv(A,b):return tuple(dot(row,b) for row in A)
def transpose(A):return tuple(zip(*A))
def sub(x,a,y):return tuple(u-a*v for u,v in zip(x,y))

def kernel(rows,d):
    basis=[]
    for row in rows:
        v=row
        for p in basis:
            v=sub(v,dot(v,p)/dot(p,p),p)
        if dot(v,v):
            basis.append(v)
    P=tuple(tuple(F(i==j)-sum(u[i]*u[j]/dot(u,u) for u in basis)
                  for j in range(d)) for i in range(d))
    assert transpose(P)==P
    for row in P:assert mv(P,row)==row
    for row in rows:assert not any(mv(P,row))
    return P

def traces(P):return sum(row[i] for i,row in enumerate(P))
def matrix(D,a):
    # Full row rank follows from the identity block. The tail couples all coordinates.
    return [tuple(F(int(i==j) if j<2*D else ((i+3)*(j+5)+i*i+j*j)%7-3)
                  for j in range(4*D)) for i in range(a,D+a)]

for D in [1,2,7,13]:
    d=4*D
    A,B=matrix(D,0),matrix(D,D)
    R=kernel(A+B,d)
    assert traces(R)==2*D
    h=max(range(d), key=lambda i:R[i][i])
    assert dot(R[h],R[h])==R[h][h]>=F(1,2)
    P=kernel(B,d)
    assert traces(P)==3*D
    assert sum(P[i][i]/F((D+1+i)**2) for i in range(d))/d>=F(3,4*(5*D)**2)
    if D>2:continue
    states=[tuple(F(s*(j==i)) for j in range(d)) for i in range(d) for s in (-1,1)]
    ref={}
    cov={}
    for sign in [0,1,-1]:
        seen=Counter()
        G=[[F(0)]*(1+2*d) for _ in range(1+2*d)]
        first=[F(0)]*len(G)
        cross=[F(0)]*d
        count=0
        for r,c,v in product((-1,1),states,states):
            w=v if sign==0 else sub(v,1,mv(P,sub(v,sign*r,c)))
            assert dot(w,w)<=2
            assert mv(B,w)==mv(B,v)
            seen[(r,)+mv(A,c)+mv(B,w)]+=1
            x=(r,)+c+w
            for i,y in enumerate(x):
                first[i]+=y
                for j,z in enumerate(x):G[i][j]+=y*z
            for i in range(d):cross[i]+=r*c[i]*w[i]
            count+=1
        assert all(z==0 for z in first)
        if not sign:ref,cov=seen,G
        assert seen==ref and G==cov
        assert all(cross[i]/count==sign*P[i][i]/d for i in range(d))
    print('D =',D,'samples per law =',count,'exact covariance and observation law matched, signed trace gain = 3/4')
print('Kernel projector, two restrictions and leverage checks passed for D = 1, 2, 7, 13.')
