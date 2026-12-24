"""Exact checks of the entropy seed, a hidden bit, and sequential reflection powers."""
from fractions import Fraction as F
from itertools import product
from math import prod

# Strong-coupling illustration. Upper bound -log(1-delta) <= delta/(1-delta).
for side in [128,160,192,256]:
    delta=6*side**3*F(1,2)**(side//4)
    bound=4*delta/(1-delta)
    if side>=160:assert bound<F(1,676)
    print('side',side,'seed upper',float(bound))

def expectation(data,power):
    return sum(val**power*weight for val,weight in data)

# In an equal mixture of deterministic bits the phase diagonal always vanishes.
bit=[(F((i-j)**2,2),F(1,4)) for i,j in product((0,1),repeat=2)]
m=expectation(bit,1)
center=[(v-m,p) for v,p in bit]
assert m==F(1,4)
assert expectation(center,2)==F(1,16)
assert expectation(center,16)==F(1,4)**16
assert all((i-i)**2==0 for i in (0,1))
print('visible bit variance',expectation(center,2),'sixteenth moment',expectation(center,16))

# Factorized auxiliary model. Within one phase the field is a phase-dependent
# constant times four independent 1D two-state fields (nonzero single mean).
# Every axis in a reflected hypercube contributes eight mirror pairs.
def pair(stationary,alpha,shift):
    return stationary**2+(1-stationary**2)*alpha**(2*shift)
def grid(gaps):
    return prod(pair(F(2,3),F(1,2),r)**8 for r in gaps)*expectation(center,16)
v=grid([1]*4)
for j in range(1,9):
    val=grid([j]*4)
    assert val<=v
    v=val
assert v>F(2,3)**64*expectation(center,16)
assert prod((F(2,3)**2)**8 for _ in range(4))*expectation(center,16)==F(2,3)**64*expectation(center,16)
print('four-axis reflection limit coefficient',F(2,3)**64)

# Addition of a decoupled global sector costs log 2 per torus.
# H/log(2) computed without transcendental arithmetic.
for s in [8,16,40]:
    for t in [s,s+1,2*s-1,2*s,7*s+1,9001*s]:
        k=1
        while 2*k*s<=t:k*=2
        H=1-F(s,t)**4+16*(1-F(s,2*t))*sum((1-F(k*s,t)**j)/((2*k)**j) for j in range(1,4))
        assert 0<=H<=1+F(84,k)
print('18 entropy comparisons passed')
