"""Discrete algebra controls and an independent Schur-kernel factor check."""
import math
from fractions import Fraction as Q

# Test the diagonal cancellation in (1) and the localization in (7).
n = 17
p = [Q(1, 4), Q(1, 2), Q(1, 4)]
def conv(x):
    return [sum(p[j]*x[(i+j-1)%n] for j in range(3)) for i in range(n)]
def dot(x,y):
    return sum(u*v for u,v in zip(x,y))
chi = [Q(i, n) for i in range(n)]
diag = dot(p,p)
missed = 0
for shift in range(n):
    mu = [Q(0) for _ in range(n)]
    for k in range(n):
        mu[(k*k+shift)%n] += 1
    v = [u-1 for u in mu]
    h = conv(v)
    z = conv(h)
    assert sum(v) == 0
    raw = dot(v,z) - n*diag
    fixed = raw - diag*(sum(v)**2-n)
    assert fixed == dot(h,h) and raw != fixed
    f = [x*y for x,y in zip(chi,v)]
    pos = dot(chi,[u*u for u in h])
    err = dot(h,[k-x*y for k,x,y in zip(conv(f),chi,h)])
    assert dot(f,z) == pos+err
    missed += (err != 0)
assert missed
print('Discrete self subtraction and localization cases', n)
print('Cases detecting omission of the commutator', missed)
# Fourier sign and branch checks, including purely normal frequencies.
hits = wrong = 0
for u in (0, 0.01, 1, 31):
    for v in (-4,-1,0,1,4):
        if not u and not v:
            continue
        z = complex(u,v)
        for a in (.03125, .5, .95, 1, 1.45, 2, 3.2, 6.5):
            r = z**(-a)
            x = z.conjugate()**a*(u*u+v*v)**(-a)
            assert abs(r-x) <= 1e-12*abs(r)
            wrong += abs(r-x.conjugate()) > 1e-5*abs(r)
            hits += 1
assert wrong
print('Frequency sign tests',hits,'detecting the opposite sign',wrong)
