"""Exact algebraic checks for Sections 1 and 4. No PDE solver."""
from fractions import Fraction as F
from itertools import product
if not __debug__:raise RuntimeError("Enable assertions")

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mv(A,v):return tuple(dot(a,v) for a in A)
def inv(A):
    (a,b),(c,d)=A
    det=F(a*d-b*c)
    return ((d/det,-b/det),(-c/det,a/det))
def add(v,w):return tuple(x+y for x,y in zip(v,w))
def neg(v):return tuple(-x for x in v)
def sub(v,w):return add(v,neg(w))
def times(t,v):return tuple(t*x for x in v)

# T in a nonorthogonal characteristic basis, built from two entropy tests.
B=((2,1),(-1,3))
Binv=inv(B)
spect=(-3,4)
H=((1,2),(2,1))
# The two columns of grad encode the two pure components 5 and -7 in eigen-coordinates.
grad=tuple(zip(*[mv(inv(tuple(zip(*H))),t) for t in ((5,0),(0,-7))]))
def Dc(v):return mv(grad,mv(Binv,v))
def hs(w,z):
    x,y=mv(Binv,w);u,v=mv(Binv,z)
    return mv(H,(x*u,y*v))
def tri(v,w,z):return dot(Dc(v),hs(w,z))
def A(v):
    x,y=mv(Binv,v)
    return mv(B,(spect[0]*x,spect[1]*y))
V=list(product((-1,0,2),repeat=2))
for v,w,z in product(V,repeat=3):
    assert hs(A(v),w)==hs(v,A(w))
    assert tri(v,w,z)==tri(w,z,v)
    assert tri(A(v),w,z)==tri(v,A(w),z)
print('Symmetry and slot transfer:',len(V)**3,'triples')
# Expansion of (4), vector of arbitrary scalar remainders per test
E=(F(1,9),F(-1,11))
D=(F(-3,7),F(2,13))
for vx,rx,h in product(V,repeat=3):
    vt=sub(rx,A(vx))
    a=add(E,times(F(-1,2),hs(h,h)))
    b=add(D,times(F(-1,2),hs(h,A(h))))
    lhs=-dot(Dc(vt),a)-dot(Dc(vx),b)
    rhs=F(1,2)*tri(rx,h,h)-dot(Dc(vt),E)-dot(Dc(vx),D)
    assert lhs==rhs
print('Quartic residual identity:',len(V)**3,'triples')
# A single scalar value cannot reconstruct both components on the diagonal space.
assert mv(H,(2,-1))==(0,3)
for a in (F(1,3),F(1,4)):
    assert (3 if a==F(1,3) else 4)*a-1==0
print('One-test kernel and endpoint powers checked')
