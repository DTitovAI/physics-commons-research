"""Exact checks of planar allocation estimates, including the near and far split."""
from fractions import Fraction as Q
from itertools import product
assert __debug__
a,b=Q(8,5),Q(5,3)
t,f=Q(2,3),Q(4,5)
assert a*a*(2-a)>1 and b*b*(2-b)<1
assert Q(31,40)>f*f
assert (2-f*f)/b>Q(1,2) and b/a<Q(3,2)
assert 1-(2-f*f)/b==Q(23,125)<Q(3,16)
assert 1-(2-t*t)/b==Q(1,15)
near=4*t*t+4*b*Q(2,15)**2
assert near<2
print('Repeated color upper bound on distance squared',near)
assert Q(1,3)==2-b<2-a==Q(2,5)
assert 2*f*f>2-a
far=f/3+(2-b)/(6*f)
assert far==Q(4,15)+Q(5,72)>Q(1,3)
print('Power cut beyond 4/5',far)
pi_low=Q('3.14')
sqrt3_high=Q(26,15)
assert sqrt3_high**2>3
assert 1/(3*(2-a))==Q(5,6)>3*sqrt3_high/(2*pi_low)
values=[s*s*((2-s)/2+pi_low/(9*sqrt3_high)) for s in (a,b)]
assert min(values)>1
print('Normalized area lower bounds at 8/5 and 5/3',*values)
for x,y in product(map(Q,range(1,31)),repeat=2):
    d=max(x,y)
    assert d*d+(x*x-y*y)/3>=d*x
    assert (d*d+(x*x-y*y)/3==d*x)==(x==y)
print('Power cut endpoint pairs',900)
