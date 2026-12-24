"""Exact coefficient checks for the two logically separate estimates."""
from fractions import Fraction as F
from itertools import product
import json
x=F(1,25)
def g(y):return ((1+y)*(1+y*y))**2-1
assert g(g(x))**2 < 24*x*x and 3*g(g(x))**2 < 1
cost=4*(F(4,576)+F(3,24))
assert cost==F(19,36)<F(2,3)  # log 2 > 2/3 by integrating 1/x
base=2*(F(8,576)+F(9,48))**4
assert base<F(1,256)
def relative(u):
    return F(64,2**u)*(F(1,8)+F(9,2*12**u))**4
assert relative(2)<1 # each factor decreases
# d grows like K^a, K at most beta^p. The two leftover logarithms
# each multiply a strictly negative power at the endpoint.
p=F(2,7)
a=F(1,2)
assert 3*a<2                       # transverse error with log^4 K
assert 7*p*a==1                    # small-cell hypothesis
assert (4-a)*p==1                  # main tube cost
assert (4-3*a)*p-1==-F(2,7)        # coarse-edge cost with log beta
assert p-F(1,4)==F(1,28)
tau=3-7
assert 7+3+2*tau==2               # beta*d^3*tau^2
assert 9-7==2                     # d^9/beta after absorption
assert 3+tau==-1                  # relative coefficient in Gaussian
assert F(3,2)+tau/2<0
# Scalar trace doubling and four-factor cancellation on sample spectra
def z(t,ev):return sum(r**t for r in ev)
def odd(t,ev):return sum(r**t for r in ev[1::2])
samples=0
for a1,a2,a3 in product([F(0),F(1,9),F(2,3),F(99,100)],repeat=3):
    ev=[F(1),a1,a2,a3]
    for n in [3,7,16]:
        assert odd(2*n,ev)<=odd(n,ev)**2
        assert z(2*n,ev)<=z(n,ev)**2
        assert z(2*n,ev)-1<=(z(n,ev)-1)**2
        samples+=1
print(json.dumps(dict(first_relative=str(256*base),induction_upper=str(relative(2)),
  log_cost=str(cost),spectra_tests=samples,cutoff_exponent=str(p),
  coarse_edge_exponent=str((4-3*a)*p-1),gain_in_log_coefficient=str(p/F(1,4))),sort_keys=True))
