"""Exact rational small cases for number estimates and operator identities."""
from fractions import Fraction as F
from math import comb, factorial
from itertools import product
assert __debug__
def add(A,B):
    y=A.copy()
    for key,val in B.items():y[key]=y.get(key,0)+val
    return {i:x for i,x in y.items() if x}
def scale(d,A):return {i:d*x for i,x in A.items() if d*x}
# Coordinates on |i><j| / sqrt(i! j!). The loss map is exact here.
def loss(A,t):
    e=t*t
    out={}
    for (i,j),z in A.items():
        for l in range(min(i,j)+1):
            k=i-l,j-l
            out[k]=out.get(k,0)+z*t**(i+j-2*l)*(1-e)**l/factorial(l)
    return out
def defect(A,x):
    d={}
    for (i,j),z in A.items():
        if i:d=add(d,{(i-1,j):z})
        d=add(d,{(i,j+1):-x*(j+1)*z})
    return d
def dual(A,t,M):
    e=t*t
    d={}
    for (i,j),z in A.items():
        for l in range(M-max(i,j)):
            k=i+l,j+l
            w=comb(i+l,l)*comb(j+l,l)*factorial(l)
            d[k]=d.get(k,0)+t**(i+j)*(1-e)**l*z*w
    return d
def crop(A,m):return {k:x for k,x in A.items() if max(k)<m and x}
def pair(A,B):
    return sum(z*B.get((i,j),0)/factorial(i)/factorial(j) for (i,j),z in A.items())
T=[F(1,5),F(1,2),F(4,5),F(99,100)]
count=0
for t in T:
    A={(i,j):F(3*i+2-j,1+i+j) for i,j in product(range(7),repeat=2)}
    B={(i,j):F(2*i-3*j+1,i+2) for i,j in product(range(7),repeat=2)}
    assert pair(loss(A,t),B)==pair(A,dual(B,t,7))
    for i,j,x in product(range(6),range(6),[F(1,17),F(1,2),F(13,15)]):
        e=t**2
        D=1-(1-e)*x
        v=e*x/D
        h={(i,j):F(1)}
        assert loss(defect(h,x),t)==scale(D/t,defect(loss(h,t),v))
        u=1-e+e*x
        assert crop(dual(defect(h,x),t,9),8)==crop(scale(1/t,defect(dual(h,t,10),u)),8)
        count+=1
print(count,"loss and adjoint ladder identity pairs plus four trace-duality checks passed")
# Equal transmissions give the indicated binomial and negative binomial label laws.
cases=0
for t in T:
    e=t*t
    for i,j in product(range(7),repeat=2):
        for k in range(14):
            assert sum(comb(i,l)*comb(j,k-l) for l in range(k+1))==comb(i+j,k)
            assert sum(comb(i+l,l)*comb(j+k-l,k-l) for l in range(k+1))==comb(i+j+1+k,k)
            cases+=1
        assert sum(comb(i+j,k)*e**(i+j-k)*(1-e)**k for k in range(i+j+1))==1
print(cases,"two-mode label aggregation pairs passed")
# r=2, s=3 exact root family and two time steps with order 2 in between.
for v in [F(1,100),F(1,5),F(1,2),F(3,5)]:
    x=v+v*v
    e=(1-x)/(1-v*v)
    D=1-(1-e)*x
    assert v==e*x/D and F(0)<e<1
    assert D/e==1+v>1
    assert x==1-e+e*v*v
    # Beginning order 3/2: h_{3/2}(z^2)=z^2/(1+z)
    z=v
    m=z*z/(1+z)
    w=(-1+(1+4*float(m))**.5)/2
    assert abs(w+w*w-float(m))<1e-14 and 0<w<float(m)<float(z*z)
    assert (1-z*z)/(1-m)*m/(z*z)<1
print("4 exact strict thresholds and 4 mixed-order splitting checks passed")
# Settling for the identity channel would miss escaping Fock projections.
# Loss of a coherence |0><j| damps it by eta^(j/2).
for t in T:
    for j in [5,25,150]:
        assert loss({(0,j):F(1)},t)=={(0,j):t**j}
assert loss({(0,150):F(1)},F(1))=={(0,150):F(1)}
print("12 coherence tests and the unit-transmission negative control passed")
print("finite checks passed")
