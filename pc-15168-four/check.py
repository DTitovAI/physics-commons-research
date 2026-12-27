"""Check scalar implications exactly. Additional sample geometries are diagnostics."""
import math as m
from fractions import Fraction as Q

assert __debug__
lo, hi = Q(314, 100), Q(22, 7)
u = Q(29, 5)
# sqrt(2) is strictly between 1.4 and 1.415.
assert Q(7, 5)**2 < 2 < Q(1415,1000)**2
assert 3+2*Q(7,5) == u
assert Q(9,64)/(1-1/u**2) < (2-Q(1415,1000))/4
assert Q(10,11)+Q(23,55)/u < 1
assert (Q(11,5)+Q(5,11))/2 == Q(73,55)
assert (Q(11,5)-Q(5,11))/2 == Q(48,55)
print("Packing: angle, split and opposite-site inequalities passed")
# (C^2+1) >= 2(C+1) for C=1+sqrt(2) and above.
# For B>1 the difference between (B-1)/(B+1) and (1-1/B)^2
# is (B-1)/(B^2(B+1)).
q=Q(317,1000)
assert (1-(hi/48)**2/2)/hi>q
assert (q*48)**2>36
assert 2*(q*q-Q(1,48**2))>Q(16,81)
T=Q(9,4)
assert 1/(Q(1,2)-1/T)==18
assert 2/T==Q(8,9) and 18/(2*T)==4
assert 36*Q(8,9)+4==36
# coefficients, ascending, of B(B-2)(B+1)^2 - (B-1)^3(B+2)
def mul(x,y):
    z=[0]*(len(x)+len(y)-1)
    for i,v in enumerate(x):
        for j,w in enumerate(y):
            z[i+j]+=v*w
    return z
a=mul([0,-2,1],[1,2,1])
b=mul([-1,3,-3,1],[2,1])
assert [i-j for i,j in zip(a,b)]==[2,-7,0,1,0]
assert 36**2>7
assert Q(9,2)/lo<Q(3,2)
assert 9/(Q(4,9)-T/48)<(Q(78,10)-3)**2
assert Q(78,10)<5*lo/2
assert (48-13)**2>25*48 and (47-13)**2<25*47
print("Covering: sign split, angle polynomial, cone and cutoff inequalities passed")
def geom(p):
    a=m.pi/p
    C=1/m.tan(a)
    return a,C,.5*m.acosh(C*C),m.acosh(C)
def test_packing(p):
    a,C,r,R=geom(p)
    for s in [1.e-6,m.log(2.2), R/2,R]:
        for j in range(49):
            u=j*a/48
            # offsets from a side-neighbor direction
            def dist_cos(d,v):
                return m.cosh(d)*m.cosh(s)-m.sinh(d)*m.sinh(s)*m.cos(v-u)
            assert s<2*r
            count=sum(dist_cos(2*r,v)<C*C-1.e-10 for v in (-2*a,0.,2*a))
            count+=int(dist_cos(2*R,a)<C*C-1.e-10)
            assert count>=3
for p in range(8,201):
    test_packing(p)
for p in range(48,10001):
    a,C,r,R=geom(p)
    phi=m.acos((m.cosh(r)-float(T))/m.sinh(r))
    theta=lambda d:2*m.atan(m.exp(-d/2))
    assert m.sqrt(p)*(phi+theta(r))<2.5*m.pi
    assert 2+2+(theta(0)+theta(2*r))/a+1+(phi+theta(r))/a<p
print("Additional samples: 37,828 packing locations and 9,953 covering orders")
a,C,r,R=geom(7)
s=.5
assert 2*r+s<2*R and m.cos(3*a)<m.tanh(s/2)/m.tanh(2*r)<m.cos(a)
print("Control p=7: the two adjacent neighbors count, the third and opposite do not")
# A check of the counting assumptions at small vertex valence.
assert m.cosh(.01)*m.cosh(1)-m.sinh(.01)*m.sinh(1)*m.cos(2*m.pi/5)<m.cosh(1)
print("Control valence 5: an adjacent old disk covers the short radial step")
