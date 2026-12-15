"""Exact auxiliary checks for the bounded-temperature hierarchy."""
from fractions import Fraction as Q
from math import comb

for m in range(1,41):
    a=Q(1)-Q(1,3**m)
    nu=6*a/(4+5*a)
    assert nu==Q(6*(3**m-1),9*3**m-5)
    assert Q(2,3)-nu==Q(8,3*(9*3**m-5))
    old=Q(2*(4**m-1),3*4**m-1)
    assert (nu==old if m==1 else nu<old)
    # Exponents of Q in S, B, epsilon and U.
    S=1-nu/2
    ep=(nu-S)/2
    assert ep<=0 and (S-ep)*a==nu
    assert S/2-1-ep==-nu
    assert 2*S-2==-nu
    t=0
    alloc=0
    for j in range(1,m+1):
        k=(S+t)/2
        old_t=t
        t=(2*S-2*ep+t)/3
        assert 2*k-old_t==S
        assert 2*ep+3*t-2*k==S
        assert 2*t-k<=S
        alloc+=(2*Q(j-1))/3**j
    assert t==nu and alloc<Q(1,2)
    if m<=4:print('rank',m,'bounded exponent',nu,'range-free exponent',old)

# For all delta <= d, the bounds below use worst-case d in each term.
d=Q(1,100)
assert 2-4*Q(5,4)**2*d>=Q(19,10)
c_delta=Q(10,19)
assert d+c_delta<1
assert 1-2*Q(5,4)**2*d>Q(1,2)
assert Q(5,4)*(d+c_delta)<Q(7,10)
assert 1-Q(7,10)>c_delta/4
assert Q(1,2)>c_delta/2
print('exponent and geometric allocation tests through m=40, uniform wall margins passed')
