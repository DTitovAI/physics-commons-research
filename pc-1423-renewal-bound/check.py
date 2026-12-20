"""Finite diagnostics for the renewal identity and the catalyst construction."""
from fractions import Fraction as F
from itertools import product
from math import ceil, sqrt, log
def dist(x,y):
    return sum(abs(a-b) for a,b in zip(x,y))/2
def apply(M,x):
    return tuple(sum(a*b for a,b in zip(row,x)) for row in M)
def diff(x,y):
    return tuple(a-b for a,b in zip(x,y))
def add(x,y):
    return tuple(a+b for a,b in zip(x,y))
# States 0,1 may succeed or enter a persistent failure at 2.
# Success flips or randomizes the state. All matrices act on columns.
cases=0
for q in (F(1,2),F(1,10),F(1,2**30)):
    A=((1-q,0,0),(0,(1-q)/2,0),(0,(1-q)/2,1))
    B=((0,q/3,0),(q,2*q/3,0),(0,0,0))
    for v in ((1,2,1),(0,1,1),(1,0,0)):
        x=tuple(F(t,sum(v)) for t in v)
        y=apply(B,x)
        p=sum(y)
        w=tuple(t/p for t in y)
        e=dist(add(apply(A,x),y),x)
        for L in (1,2,5,17,50):
            def block(t):
                z=(0,0,0)
                for _ in range(L):
                    z=add(z,apply(B,t))
                    t=apply(A,t)
                return z+(sum(t),)
            old=x
            for _ in range(L):
                old=apply(A,old)
            last=apply(B,old)
            assert block(diff(x,apply(A,x)))==diff(y,last)+(sum(last),)
            assert dist(block(w),w+(0,))<=(e+sum(last))/p
            cases+=1
print(cases,"exact capped-block tests including a never-hitting state passed.")
for m in range(1,10):
    def tau(j):
        return tuple(F(int(i<2**(m-j)),2**(m-j)) for i in range(2**m))
    def mixture(start):
        return tuple(sum(col)/m for col in zip(*(tau(j) for j in range(start,start+m))))
    eta,used=mixture(1),mixture(0)
    assert sum(eta)==sum(used)==1
    for p in (F(1),F(1,16),F(1,2**50)):
        mean=tuple(p*u+(1-p)*v for u,v in zip(used,eta))
        assert dist(mean,eta)==p*dist(used,eta)==p*(1-F(1,2**m))/m
print("27 exact inventory returns passed, including p=2^-50.")
for m,delta in product((1,5,100,10000),(.001,.025,.1,.5)):
    n=ceil(6*m*log(2)/delta**2)
    assert sqrt(m*log(2)/(2*n))<=delta/(2*sqrt(3))+1e-15
    assert delta/(sqrt(3)*(n+1))<=(1-2**(-m))/m
print("16 block-count and bound comparisons passed.")
