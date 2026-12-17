"""Independent finite checks of the upper-bound scales, rotation and the lower envelope."""
import math as m
from random import Random
r=Random(714)
for case in range(100):
    a=[float((i%17)==case%17)/(i+1)**.6 if case%2 else r.random()/(i+1)**.63 for i in range(207)]
    b=[1.]
    for i in range(1,201):
        b.append(max(a[i+6],b[-1]/m.sqrt(2)))
    assert sum(x*x for x in b)<=2*(1+sum(x*x for x in a))+1e-12
    for k in range(8,201):
        s=2**k
        h=m.floor(s*b[k]/8)
        tail=sum(h/(2*2**j*b[j]) for j in range(k,201))
        assert tail<.25 and h>=s*b[k]/16 and h>=s*a[k+6]/16
print('100 lower envelopes with spikes and tails, 19300 scale tests')
for i in range(1001):
    u=m.pi*(i/1000-.5)/2
    a=-m.tan(u/2)
    b=m.sin(u)
    matrix=(1+a*b,2*a+a*a*b,b,1+a*b)
    assert max(abs(x-y) for x,y in zip(matrix,(m.cos(u),-m.sin(u),m.sin(u),m.cos(u))))<1e-14
    t=m.hypot(1,a)
    assert 2+(t+1/t)/2<4
print('1001 rotations including both angular endpoints')
# Dyadic square sum of the multiplier envelope. Removing the zero at zero must fail.
for i in range(-2000,150):
    u=2**(i/13)
    seq=[u*2**k for k in range(201)]
    assert sum(min(x,1/x)**2 for x in seq)<1.67
assert sum(min(1,1/x)**2 for x in [2**(k-120) for k in range(201)])>100
print('2150 frequency tests, negative control detected')
