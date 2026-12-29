from itertools import product
from math import factorial as fac,prod
from fractions import Fraction as F
from collections import defaultdict
import sympy as s
# A monomial is a sorted word in x, then a sorted word in its conjugate.
def avg(p,q):
 if sorted(p)!=sorted(q):return F(0)
 return F(2*prod(fac(p.count(i)) for i in range(3)),fac(2+len(p)))
def element(i,j,k,l):
 # Frame |x> on A and |\bar x> on B.
 # P = I (x) Qbar - |vec Q><vec Q|/2
 z=defaultdict(F)
 z[(),()]+=int(i==k)*int(j==l)-F(int(i==j)*int(k==l),2)
 z[(l,),(j,)]-=int(i==k)
 z[(i,),(j,)]+=F(int(k==l),2)
 z[(l,),(k,)]+=F(int(i==j),2)
 z[(i,l),(j,k)]-=F(1,2)
 return [(p,q,c) for (p,q),c in z.items() if c]
ind=list(product(range(3),repeat=4))
E={a:element(*a) for a in ind}
def mean(a,b):
 return sum(c*d*avg(p+r,q+s0) for p,q,c in E[a] for r,s0,d in E[b])
def M(i,j,k,l,a,b,c,d):
 return (mean((i,j,a,b),(c,d,k,l))+mean((j,i,b,a),(d,c,l,k)))/2
S=s.Matrix([[M(*x,*y) for y in ind] for x in ind])
assert S==S.T
z=s.eye(9).reshape(81,1)
omega=s.eye(3).reshape(9,1)
K=s.eye(9)-omega*omega.T/3
assert S*z==K.reshape(81,1)*s.Rational(5,8)
eigs=S.eigenvals()
ka=s.kronecker_product(K,K)
assert ka*S==S==S*ka
assert eigs=={s.Rational(5,8):1,s.Rational(1,2):8,s.Rational(7,20):20,
             s.Rational(17,40):8,s.Rational(133,360):27,0:17}
print('Exact two-plane frame spectrum',eigs)
assert sum(v for k,v in eigs.items() if k)>63
def pt(a):
 return s.Matrix(9,9,lambda r,c:a[3*(r//3)+c%3,3*(c//3)+r%3])
Q=s.diag(1,1,0)
p=s.kronecker_product(s.eye(3),Q)-Q.reshape(9,1)*Q.reshape(9,1).T/2
D=2*p-s.kronecker_product(s.eye(3)-Q,Q)
assert D.eigenvals()=={0:4,1:2,2:3}
assert pt(D).eigenvals()=={0:3,1:5,3:1}
assert D.trace()==8 and D*omega==s.zeros(9,1)
print("Seed and partial transpose checked")
# Negative test for dropping the projection onto the restricted trace kernel
assert s.kronecker_product(s.eye(3),Q)*omega!=s.zeros(9,1)
# Rational comparisons
r=s.sqrt(17)
t=(1+r)/4
q=(r-3)/2
c=s.Rational(21,25)
assert 2*t**2-t==2 or s.simplify(2*t**2-t-2)==0
C=1+t/2
d=s.diag(1,1,q)
A=s.kronecker_product(d,d)
X=C*A-t/2*d.reshape(9,1)*d.reshape(9,1).T
X=s.MutableDenseMatrix(X)
X[8,8]+=t*q**2
assert (X*omega).applyfunc(s.simplify)==s.zeros(9,1)
H=s.MutableDenseMatrix(X-c*K)
for a,b in ((0,1),(0,2),(1,2)):
    w=-H[4*a,4*b]
    assert w>0
    H[4*a,4*b]=H[4*b,4*a]=0
    for j in (3*a+b,3*b+a):
        assert s.simplify(H[j,j]-w)>0
    for j in (a,b):
        H[4*j,4*j]-=w
assert all(s.simplify(H[4*j,4*j])==0 for j in range(3))
print("Fixed-kernel residual on the three pairs checked exactly")
assert F(4123,1000)**2<17<F(4124,1000)**2
lo,hi=F(1123,2000),F(562,1000)
assert hi**2<F(316,1000) and lo-hi**2>F(245,1000)
assert (1-lo)**2/(1+2*lo)<F(91,1000)
assert 2*F(316,1000)**2<F(1,5)
assert F(4,3)+F(1,5)/F(245,1000)<F(43,20)
tmax=F(1281,1000)
delta=F(9,50)
gmax=tmax*(F(91,1000)+(F(43,20)+F(7,24))*delta**2/2)
margin=F(7,20)*(F(21,25)-gmax)-delta*tmax
print("Radius",delta,"g <",gmax,"strict margin >",margin)
assert gmax<F(168,1000) and margin>F(4,1000)
assert F(21,25)*F(7,20)==F(294,1000)
# Gram and trace identities for a block with one distinguished direction
a,b,g=s.symbols('a b g',real=True)
assert s.expand(8*(a**2+2*b**2+8*g**2)-(a+8*g)**2-(7*a*a+16*b*b-16*a*g))==0
print("Moving-kernel completion identity passed")
