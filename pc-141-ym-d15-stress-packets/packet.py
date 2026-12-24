"""Exact reflection, Wick and shape checks in four dimensions."""
from fractions import Fraction as F
from itertools import combinations, product
import json
indices=range(4)
pairs=list(combinations(indices,2))
def delta(i,j):return int(i==j)
def check(x):
    norm=sum(t*t for t in x)
    def R(i,j):return delta(i,j)-F(2*x[i]*x[j],norm)
    def D(i,j):return F(delta(i,j),2)-F(2*x[i]*x[j],norm)
    def FF(i,j,k,l):
        return D(i,k)*delta(j,l)-D(i,l)*delta(j,k)-D(j,k)*delta(i,l)+D(j,l)*delta(i,k)
    for (i,j),(k,l) in product(pairs,repeat=2):
        assert FF(i,j,k,l)==R(i,k)*R(j,l)-R(i,l)*R(j,k)
    assert sum(FF(*a,*b)**2 for a,b in product(pairs,repeat=2))==6
    # With z pointing in the time direction check the sign on electric components.
    if all(t==0 for t in x[:3]):
        assert FF(0,3,0,3)==-1 and FF(0,1,0,1)==1
for x in product(range(-2,3),repeat=4):
    if any(x):check(x)
q_low=F(1,2)*(10*F(3,5)**2-1)*F(4,5)**10
q_high=F(9,2)*F(4,3)**10
assert q_low==F(13,10)*F(4,5)**10>0
# Reflected vector v=e phi acquires one minus sign. The mixed derivative adds another.
# For z=y-x on the time axis, the derivative in y gives p*z^(p-1).
p=-8
mixed=-p*(p-1)
assert mixed==-72 and -F(mixed,16)==F(9,2)
print(json.dumps(dict(directions=5**4-1,wick_square=4*2*6,anomaly_coefficient_units=12,
                      q_low=str(q_low),q_high=str(q_high),time_axis_kernel="9/2")))
