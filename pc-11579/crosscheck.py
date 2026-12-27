"""Finite noncommutative tests of (9) and rational stress tests for its exponents."""
from itertools import product
from fractions import Fraction as F
from math import prod
assert __debug__
I=(1,0,0,1)
Z=(0,0,0,0)
def mul(X,Y):
    a,b,c,d=X
    e,f,g,h=Y
    return a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h
def add(X,Y):
    return tuple(x+y for x,y in zip(X,Y))
def power(X,k):
    v=I
    for _ in range(k): v=mul(v,X)
    return v
def digit(n): return (n,1,n*n+1,1-n)
def word(u):
    v=I
    for n in u:v=mul(v,digit(n))
    return v
small=(-3,-2,-1,1,2,3)
A=B=Z
for n in small:A=add(A,digit(n))
for n in (-5,-4,4,5):B=add(B,digit(n))
assert mul(A,B)!=mul(B,A)
L=add(A,B)
for m in range(1,6):
    G=H=R=Z
    for j in range(m):
        R=add(R,mul(mul(power(A,j),B),power(L,m-j-1)))
    for j in range(1,m+1):
        for u in product(small,repeat=j):
            P=prod(map(abs,u))
            if P<=3 and j==m:G=add(G,word(u))
            if P>3 and P//abs(u[-1])<=3:
                H=add(H,mul(word(u),power(A,m-j)))
    assert power(A,m)==add(G,H) and power(L,m)==add(R,add(G,H))
# Moving the exceptional digit to the far right breaks the identity at depth 2.
assert power(L,2)!=add(power(A,2),add(mul(A,B),mul(L,B)))
print('Noncommuting first-crossing decomposition verified through depth 5')
# log(x) <= x, sum j^(-1-a) <= 1+1/a. Conservative rational choices.
b=F(1,8)
cases=0
for delta in map(F,('0.500001','0.55','0.75','0.99999')):
    for w in (F(20001,10000),F(5,2),F(1000000)):
        nu=(2*delta-1)/2
        D=2*(1+1/(2*delta-nu-1))
        kappa=min(1/(8*(w+1)),b*nu/(4*D))
        alpha=(1+delta)/4
        assert 0<kappa and 2*b+2*kappa*(w+1)<1
        assert nu>0 and kappa*D<b*nu/2
        assert min(delta-F(1,2),b*(2*delta-1),b*nu/2,kappa*(2*alpha-delta))>0
        cases+=1
print('Strict exponent margins verified for',cases,'parameter combinations')
