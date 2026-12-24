"""Finite controls for the conditional transfer theorem. Standard library only."""
from fractions import Fraction as F
from math import comb, prod, sqrt, fsum, cos, sin
assert __debug__
def moments(k):
    m=k+16
    rho=F(1,2**(3*k))
    d=rho/2**(3*m)
    x=list(range(2,m+2))
    def lagrange(j,z):
        return prod((z-i)/(j-i) for i in x if i!=j)
    w=1-rho
    even=[rho/m]*m
    odd=[rho/m+w*(lagrange(j,F(1))-lagrange(j,1+d)) for j in x]
    assert min(odd)>rho/(2*m) and sum(odd)==rho
    for j in x:assert abs(lagrange(j,F(1)))==comb(m,j-1)
    for n in range(m+1):
        lhs=w+sum(v*z**n for v,z in zip(even,x))
        rhs=w*(1+d)**n+sum(v*z**n for v,z in zip(odd,x))
        assert (lhs==rhs)==(n<m)
    assert (1+d)**2/4!=F(1,4)
    assert (1+d)**2/4/(1+d)**2==F(1,4)
    print("k",k,"last matching moment",m-1,"raw Gram different; corrected Gram 1/4")
for k in (4,8,16,32):moments(k)

def trans(a):return list(zip(*a))
def mul(a,b):
    return [[fsum(x*y for x,y in zip(r,c)) for c in trans(b)] for r in a]
def add(a,b,s=1):
    return [[x+s*y for x,y in zip(r,t)] for r,t in zip(a,b)]
def norm2(a):return sum(x*x for r in a for x in r)
def scaled(a,s):return [[s*x for x in r] for r in a]
def diag(x,y):return [[x,0.],[0.,y]]
def trace(a):return a[0][0]+a[1][1]
def gram(a):return mul(trans(a),a)
def rot(t):
    return [[cos(t),-sin(t)],[sin(t),cos(t)]]
def root(a):
    # Closed 2-by-2 positive square root.
    s=sqrt(a[0][0]*a[1][1]-a[0][1]*a[1][0])
    return scaled(add(a,diag(s,s)),1/sqrt(trace(a)+2*s))
def inv(a):
    (x,y),(z,w)=a
    return scaled([[w,-y],[-z,x]],1/(x*w-y*z))
def near(a,b):
    assert norm2(add(a,b,-1))<1e-24
for j in range(1,17):
    eps=2.**(-j-4)
    for sign in (-1,1):
        R=rot(.43*sign)
        loss=mul(mul(R,diag(.75*eps,.25*eps)),trans(R))
        M=diag(1.,.55)
        C=add(M,loss,-1)
        W=mul(rot(.71*sign),root(C))
        J=mul(mul(W,inv(root(C))),root(M))
        near(gram(W),C)
        near(gram(J),M)
        assert norm2(add(J,W,-1))<=eps
        # A common nearly rank-one matrix. The small direction is discarded.
        M=diag(1.,1.5*eps)
        C=add(M,loss,-1)
        W=mul(rot(.72*sign),root(C))
        J=mul(W,diag(1/sqrt(C[0][0]),0))
        near(gram(J),diag(1.,0))
        assert norm2(add(J,W,-1))<=5*eps
        assert norm2(add(mul(M,C),mul(C,M),-1))>0
print("PASS: full and truncated polar correction with noncommuting label matrices")
