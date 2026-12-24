"""Boosted shell checks in signature (+--) and contact normalization."""
from fractions import Fraction as F
from itertools import product
import json
I=range(3)
def d(i,j):
    return int(i==j)
eta=[1,-1,-1]
def square(A):
    return sum(eta[i]*eta[j]*A(i,j)**2 for i,j in product(I,repeat=2))
def tr(A):
    return sum(eta[i]*A(i,i) for i in I)
cases=0
for u in [F(0),F(1,3),F(2,5),F(4,5),F(11,12)]:
    c=(1+u*u)/(1-u*u)
    s=2*u/(1-u*u)
    v=(c,s,0)
    e=(s,c,0)
    f=(0,0,1)
    def U(i,j):
        return v[i]*v[j]-eta[i]*d(i,j)
    def a(i,j):
        return e[i]*e[j]-f[i]*f[j]
    def b(i,j):
        return e[i]*f[j]+f[i]*e[j]
    assert (square(a),square(b),tr(a),tr(b))==(2,2,0,0)
    assert (square(U),tr(U))==(2,-2)
    assert (U(0,0)**2)==a(0,0)**2+b(0,0)**2==s**4
    for i,j,k,l in product(I,repeat=4):
        assert a(i,j)*a(k,l)+b(i,j)*b(k,l)==U(i,k)*U(j,l)+U(i,l)*U(j,k)-U(i,j)*U(k,l)
    cases+=1
p=(5,3,4)
A=lambda i,j:p[i]*p[j]
assert square(A)==tr(A)==0
assert F(3,320)*5/4 == F(3,160)*5/8 == F(3,256)
assert F(3,512)*2 == F(3,256)
print(json.dumps(dict(boosts=cases,null_trace=tr(A),null_square=square(A),uv_times_b2="3/256"),sort_keys=True))
