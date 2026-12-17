"""Recompute the obstruction of DelicateNorman, review 2462. Exact rationals."""
from fractions import Fraction as F
from math import isqrt
def upperroot(q):
    h=10**15
    return F(1+isqrt(q.numerator*h*h//q.denominator),h)
pl,pu,wu,y,k,m=map(F,['.00187','.00189','.10901','.22455','1.2','.000024'])
gaps=[]
for i in range(1,20):
    c,d=F(i,2),F(i+1,2)
    L=2*k*(wu-c*pl)
    a=(2*y-m)**2/L
    J=3*m+upperroot(L)
    U=2*m+2*k*upperroot((1+d)*pu*2*a*(1-a))
    assert F(1,2)<a<1 and 2*U<J
    gap=y*y-U*(J-U)
    assert gap>F(1,500)
    gaps.append(gap)
print('19 closed bins cover [1/2,10]. All gaps > 1/500 by rational arithmetic.')
print('least certified gap (display only)',float(min(gaps)),'left endpoint',F(gaps.index(min(gaps))+1,2))
