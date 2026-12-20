"""Fixed-coupling estimates. This does NOT evaluate the ratio of partition functions."""
from fractions import Fraction as F
from math import factorial
def exp_bounds(x,K=80):
    val=sum(F(x**j,factorial(j)) for j in range(K+1))
    return val,val+F(x**(K+1),factorial(K+1))*F(K+2,K+2-x)
K=40
zlo=sum(F(100**j,factorial(j)*factorial(j+1)) for j in range(K+1))
zhi=zlo+F(100**(K+1),factorial(K+1)*factorial(K+2))/(1-F(100,(K+2)*(K+3)))
assert exp_bounds(15)[1]<zlo<zhi<exp_bounds(16)[0]
assert 114*zhi<exp_bounds(20)[0] and exp_bounds(20)[1]<115*zlo
print('20 - log z between 4 and 5; exp(20)/z between 114 and 115')
for n in [8,16,32,64]:
    total=sum(2**(4-i)*(2*2**i*n**3+1) for i in range(4))
    assert total==128*n**3+30
    print('N',n,'upper on -log Q from tree trace only',5*total)
print('no proof of Q >= 0.97')

