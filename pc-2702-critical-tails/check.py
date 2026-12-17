"""Finite exact tests of the variable-order identity and arbitrary-cut count."""
from fractions import Fraction
from itertools import product
from math import ceil, log, e
from collections import defaultdict

zero=(0,0,0,0)
def add(x,y):
    return tuple(a+b for a,b in zip(x,y))
def mul(a,x):
    return tuple(a*b for b in x)
def mm(x,y):
    a,b,c,d=x
    u,v,w,z=y
    return (a*u+b*w,a*v+b*z,c*u+d*w,c*v+d*z)
def comm(x,y):
    return add(mm(x,y),mul(-1,mm(y,x)))

# f is a sum of powers of ad with genuinely noncommuting directions.
# Evaluate at B+uW+v(E+(1-u)W)+qW, retaining q degrees 0,1.
B,W,E,A=(2,1,1,3),(1,2,2,-3),(3,-1,-1,0),(0,3,3,2)
assert comm(B,W)!=zero and comm(W,E)!=zero
S={(0,0,0):B,(1,0,0):W,(0,1,0):add(E,W),(1,1,0):mul(-1,W),(0,0,1):W}
P={(0,0,0):A}
co=defaultdict(lambda: zero)
for it in range(11):
    nxt=defaultdict(lambda: zero)
    for (i,j,k),x in P.items():
        co[i,j,k]=add(co[i,j,k],x)
        for (a,b,c),y in S.items():
            if k+c<=1:
                key=i+a,j+b,k+c
                nxt[key]=add(nxt[key],comm(y,x))
    P=nxt

def total(rows):
    out=zero
    for x in rows:
        out=add(out,x)
    return out
def jet(u,m):
    return total(mul(u**i,x) for (i,j,k),x in co.items() if j<m and k==0)
def integral(m):
    return total(mul(Fraction(1,i+1),x) for (i,j,k),x in co.items()
                 if j==m-1 and k==1)
for m in range(1,11):
    delta=add(jet(1,m),mul(-1,jet(0,m)))
    assert delta==integral(m)
    extra=total(x for (i,j,k),x in co.items() if j==m and k==0)
    assert add(jet(0,m),add(integral(m),extra))==jet(1,m+1)
    assert extra!=zero
print("Exact noncommuting polynomial: orders 1 to 10, fixed and raised jets")
for k in range(900):
    order=lambda r: ceil(log(e+r))
    assert order(2**(k+1))-order(2**k) in (0,1)
print("Order increments: 900 dyadic transitions")

def plus(x,z):
    return tuple(a+b for a,b in zip(x,z))
def test(shape):
    box=list(product(*(range(m) for m in shape)))
    hops=list(product(*(range(1-m,m) for m in shape)))
    neighbors={x:[y for y in box if sum(abs(i-j) for i,j in zip(x,y))==1] for x in box}
    count=0
    worst=Fraction(0)
    for mask in range(1<<len(box)):
        V={x for i,x in enumerate(box) if mask>>i&1}
        other=set(box)-V
        boundary=sum(any(y in other for y in neighbors[x]) for x in V)
        for z in hops:
            out=sum(plus(x,z) in other for x in V)
            charge=sum(map(abs,z))*boundary
            assert out<=charge
            if charge:
                worst=max(worst,Fraction(out,charge))
            count+=1
    assert worst==1
    return count
print("Exact arbitrary-region/displacement comparisons:",
      sum(test(s) for s in ((6,),(3,3),(2,2,2))))
