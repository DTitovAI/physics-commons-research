"""Rational certificate and checks for the lossy qutrit proof. Python >= 3.9."""
from fractions import Fraction as F
from math import comb

coefficients = [
 [0,560,1120,1680,2240],
 [1680,1680,1750,1890,2100],
 [3840,3180,2640,2235,1980],
 [6480,5120,3860,2775,1925],
 [9600,7608,5552,3654,2064],
 [13200,10800,7930,5070,2520],
 [17280,14900,11280,7200,3200],
 [21840,20160,15960,10080,3360],
 [26880,26880,22400,13440,0]
]

def polynomial(b,c):
    l=(1+b)/2
    r=l-c*b*l*(1-l)
    return l*b+c*((1-l)*(1+2*l)/3+l*b**3)-c*r*r*(1+c*b*l)

def bern(n,i,t):
    return comb(n,i)*t**i*(1-t)**(n-i)

def certificate(b,c):
    return sum(F(a,26880)*bern(8,i,b)*bern(4,j,c)
               for i,row in enumerate(coefficients) for j,a in enumerate(row))

assert __debug__
assert all(a>=0 for row in coefficients for a in row)
# Degree at most 8 in b and 4 in c. Interpolation proves the identity.
for i in range(9):
    for j in range(5):
        b,c=F(i,8),F(j,4)
        assert polynomial(b,c)==certificate(b,c)
print("Bernstein identity on 9 x 5 grid, nonnegative coefficients:",45)
assert polynomial(F(1),F(1))==0
assert polynomial(F(0),F(1))==F(1,12)

def check_pair(r,k):
    m=1-r
    a=r-k*m*r
    # Time derivative of 3 exp(-3t) m^2 r exp(K(t)D).
    dr=r-F(1,3)
    assert 9*m*m*r+6*m*r*dr-3*m*m*dr==m*(1+3*r)
    assert -3*m*m*r*(k/3)==m*(a-r)
    assert 6*m*m+6*m*dr==4*m
    # Independent substitution x=exp(-t) in the mass integral.
    x=(3*r-1)/2
    assert F(4,3)*((1-x*x)-2*x*(1-x))==3*m*m

seen=set()
for i in range(50,100):
    r=F(i,100)
    m=1-r
    k=min(F(1),r/(m*r+m*(1+2*r)/3))
    seen.add(k==1)
    if k<1:
        assert k*m*(1+2*r)/3==r-k*m*r
    else:
        assert m*(1+2*r)/3<=r*r
    check_pair(r,k)
assert len(seen)==2
print("Both tilt regimes, time and mass identities: 50 rational cutoffs")

# Projective and nonprojective frames in three real coordinates, tested as
# complex POVMs. The two bases have nontrivial cross terms.
def outer(v):
    return tuple(x*y for x in v for y in v)
def add(*args):
    return tuple(map(sum,zip(*args)))
def mul(a,x):
    return tuple(a*v for v in x)
def trprod(A,B):
    return sum(a*b for a,b in zip(A,B))
def mm(A,B):
    return tuple(sum(A[3*i+k]*B[3*k+j] for k in range(3))
                 for i in range(3) for j in range(3))
I=tuple(F(i==j) for i in range(3) for j in range(3))
O=mul(0,I)
P=[outer([F(i==j) for j in range(3)]) for i in range(3)]
P.extend(outer([F(2,3)-F(i==j) for j in range(3)]) for i in range(3))
P.append(P[0])
w=[F(1,9),F(1,6),F(1,6),F(1,6),F(1,6),F(1,6),F(1,18)]
assert add(*(mul(3*t,A) for t,A in zip(w,P)))==I
def S(M):
    return add(*(mul(3*t*trprod(M,A),A) for t,A in zip(w,P)))
negative=0
for i,A in enumerate(P):
    pp,plane=F(0),O
    r=F(3,5)
    m=1-r
    for j,B in enumerate(P):
        s=trprod(A,B)
        if s==1:continue
        weight=3*w[i]*w[j]*(1-s)
        Pi=mul(1/(1-s),add(A,B,mul(-1,mm(A,B)),mul(-1,mm(B,A))))
        assert mm(Pi,Pi)==Pi
        pair=mul(F(1,2),add(Pi,mul(r*r,add(A,B,mul(-1,Pi))),mul(r,add(A,mul(-1,B)))))
        pp+=weight
        plane=add(plane,mul(weight,pair))
    assert pp==2*w[i]
    raw=mul(1/pp,plane)
    ideal=add(mul(F(1,3),I),mul((1+3*r)/4,add(A,mul(-F(1,3),I))))
    corrected=add(ideal,mul(-m*r/4,add(A,mul(-1,S(A)))))
    assert raw==corrected
    negative+=int(raw!=ideal)
assert negative>0
print("Seven labels including a repeated ray. Dropping the frame term fails for",negative)
