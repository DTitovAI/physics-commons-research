"""Exact small tests of a shared-action generating map and of the separator identity."""
from fractions import Fraction as Q
from itertools import product
assert __debug__
def deriv(i,j):
    # S(u,P)=(u+gamma)P+((u+P)^3-(u-P)^3)/600 in a patch
    u,p = Q(i,10),Q(j,10)
    a = p/50    # S_uu
    b = 1+u/50  # S_uP
    d = p/50    # S_PP
    # derivative output (Q,P) with respect to input (u,p)
    return b-d*a/b,d/b,-a/b,1/b
def mul(a,b):
    return [[sum(c*d for c,d in zip(r,l)) for l in zip(*b)] for r in a]
def det(m):
    (a,b,c),(d,e,f),(g,h,i)=m
    return a*(e*i-f*h)+b*(f*g-d*i)+c*(d*h-e*g)
count=0
for i,j,k in product(range(-3,4),repeat=3):
    a,b,c,d=deriv(i,j)
    f,g,h,l=deriv(k,j)
    # The local Jacobians may be tested at arbitrary base points.
    xy=mul([[1,0,0],[0,f,g],[0,h,l]],[[a,0,b],[0,1,0],[c,0,d]])
    full=mul([[1,0,0],[0,1,1],[0,0,1]],mul([[1,0,0],[0,1,0],[Q(i,13),Q(k,11),1]],xy))
    assert det(full)==1
    count+=1
# Discrete cut-and-stack analogue. An invariant A is preserved by a cyclic shift
# of one angle at fixed height relative to a moving floor b(x).
for n in range(3,16):
    b=[i*i%7-3 for i in range(n)]
    w=[i%5-2 for i in range(n)]
    H=[b[i]-b[i-1] for i in range(n)] # F sends z<0 to z<H
    assert sum(H)==0
    signal=sum(w[i]*H[i] for i in range(n))
    alt=sum((w[i]-w[(i+1)%n])*b[i] for i in range(n))
    assert signal==alt
    assert abs(signal)<=sum(abs(w[i]-w[(i+1)%n])*abs(b[i]) for i in range(n))
assert any(b)
print("Shared-action determinant tests",count,"finite separator identities",13)
