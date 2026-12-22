"""Exact arithmetic for all finite cases of the discovery test."""
from fractions import Fraction as Q
from math import comb
for R in range(2,9):
    h = 3 if R==2 else 2
    z = Q(1,R**(h-1))
    a = 1+z
    u = 1-a**(-R)
    d = Q(3,10) if R<4 else Q(2,5)
    B = a**R/((R-1)*(1-d))
    m = Q(R-1,R) if R>2 else Q(1)
    def U(l):
        return m/a*sum(comb(l,k)*z**k*max(B,B**(k-1)) for k in range(2,l+1))
    def M(v,c):
        return (1-Q(1,R))**(v-1)*sum(Q(comb(v-2+j,j),R**j) for j in range(c))/a**(c-1)
    if R>=3:
        assert M(2,1)==M(2,2)==m and a**-2<=m
    x=U(R)
    if R==3:
        assert U(2)<d and B==Q(320,189)
        assert max([M(3,c) for c in range(1,4)]+[a**-3])==Q(5,9)
        x=(z*z*B*(Q(2,3)+Q(10,9))+z**3*B*B*Q(5,9))/a
        parallel=(3*R*Q(1,R**(2*h))+R*(R+1)*Q(1,R**(3*h)))/(1-d)
        assert parallel<d and x<Q(296,1000)
        x=max(x,parallel,U(2))
    assert B*u<1 and x<d and U(R+1)<1,(R,x,d,U(R+1))
    print('D',R+1,'h',h,'B*u',B*u,'reduced root',x,'target',d,'full root',U(R+1))
