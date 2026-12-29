"""Exact recheck of the 7/20 ball's frame spectrum, via a polynomial
identity and moments. Integer matrix arithmetic uses Python objects.
"""
import itertools as it
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, lcm, prod
import numpy as np

if not __debug__: raise RuntimeError("Assertions required")
pairs=list(it.product(range(3),repeat=2))
idx=list(it.product(range(9),repeat=2))
def poly(i,j):
    a=[0]*6
    a[i]+=1
    a[3+j]+=1
    return [(int(i==j),(0,)*6),(-1,tuple(a))]
def mul(P,Q):
    return [(u*v,tuple(x+y for x,y in zip(m,n))) for u,m in P for v,n in Q if u*v]
def twice_J(r,c):
    i,j=pairs[r]
    k,h=pairs[c]
    a=[(2*v,m) for v,m in poly(h,j)] if i==k else []
    b=mul(poly(i,j),poly(h,k))
    return a+[(-v,m) for v,m in b]
@lru_cache(None)
def mean(m):
    return F(2*prod(factorial(x) for x in m[:3]),factorial(2+sum(m[:3]))) if m[:3]==m[3:] else F(0)
J=[[twice_J(a,b) for b in range(9)] for a in range(9)]
def avg(a,b,c,d):
    return sum((p*mean(m) for p,m in mul(J[a][c],J[d][b])),F(0))/4
L=np.array([[avg(a,b,c,d) for c,d in idx] for a,b in idx],dtype=object)
flip=[9*(3*(a%3)+a//3)+3*(b%3)+b//3 for a,b in idx]
L=(L+L[np.ix_(flip,flip)])*F(1,2)
assert np.array_equal(L,L.T)
w=np.eye(3,dtype=int).reshape(-1).astype(object)
K=np.eye(9,dtype=int).astype(object)-np.outer(w,w)*F(1,3)
Q=np.kron(K,K)
X=np.eye(9,dtype=int).reshape(-1).astype(object)
assert np.array_equal(L@X,K.reshape(-1)*F(5,8))
expected={F(7,20):20,F(133,360):27,F(17,40):8,F(1,2):8,F(5,8):1}
scale=lcm(9,*[v.denominator for v in L.flat],*[v.denominator for v in expected])
def ints(U):
    return np.array([[int(v*scale) for v in row] for row in U],dtype=object)
A,P=ints(L),ints(Q)
assert np.array_equal(A,L*scale) and np.array_equal(P,Q*scale)
assert np.array_equal(P@A,A*scale)
assert P.trace()==64*scale
unit=np.eye(81,dtype=int).astype(object)
R=P.copy()
M=unit.copy()
for j,val in enumerate(expected,1):
    R=R@(A-int(val*scale)*unit)
    M=M@A
    assert M.trace()==sum(mult*int(scale*root)**j for root,mult in expected.items())
assert np.all(R==0)
print("Exact frame polynomial vanishes on the 64-dimensional support, dimension outside 17.")
print("Trace moments and multiplicities:",[(str(v),k) for v,k in expected.items()])
print("Mean projection 5K/8. Least frame eigenvalue on the support:",str(min(expected)))
