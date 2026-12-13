"""The multiplicities can be huge. Evaluate the exact formulas, without discretizing."""
from fractions import Fraction as Q
from math import log2
assert __debug__
def power(m,N):
    a=m/N
    cost=N*a**4/12
    err=N*a**2/4
    assert err**3 == 3*m**2*cost/16
    return cost,err
def lg(q):
    return log2(q.numerator)-log2(q.denominator)
cap=Q(1,1000)
var=Q()
print("j  -log2(tolerance)  -log2(error)  power   log2(error/tolerance^(3/7))")
for j in range(1,129):
    m=cap/(j*j)
    cost,err=power(m,2**(j*j))
    var += 2*m
    assert var < 4*cap
    if j in [1,4,8,16,32,64,128]:
        print(j,"%.4f %.4f %.6f %.4f"%(-lg(cost),-lg(err),lg(err)/lg(cost),lg(err)-3*lg(cost)/7))
for n in range(1,1025):
    cost,err=power(cap,n)
    cost2,err2=power(cap,n+1)
    assert cost2 < cost <= 8*cost2 and err2 < err <= 2*err2
print("128 fixed-data blocks and 1024 neighboring varying-data scales: OK")
