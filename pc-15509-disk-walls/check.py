"""Auxiliary arithmetic. Does not estimate the unknown uniform constants."""
from fractions import Fraction as Q
from itertools import product

# Powers in h of the terms in the two upper-space mass bounds,
# ignoring the displayed logarithmic multipliers in the proof.
radius, width, inverse_K = Q(2), Q(7,2), Q(6)
mass = 2*radius
assert width > radius > 1
assert width < mass < width + 1
assert mass < inverse_K
assert (inverse_K-mass)/2 == 1
print('Exponents for r, w, r^2, wh, 1/K:',radius,width,mass,width+1,inverse_K)
print('Residual powers multiplying log factors:',mass-width,width+1-mass,inverse_K-mass)
print('Frequency scale exponent:',(inverse_K-mass)/2)

# Check real-part cancellation with complex Hermitian cross terms.
samples = [complex(x,y) for x,y in product(range(-1,2),repeat=2)]
count = 0
for u,v,z in product(samples,repeat=3):
    def form(a,b,c,d):
        return -3*a*c.conjugate()+5*b*d.conjugate()+z*a*d.conjugate()+z.conjugate()*b*c.conjugate()
    assert form(u,v,-u,v).real == (-form(u,0,u,0)+form(0,v,0,v)).real
    count += 1
print('Hermitian sign-change tests:',count)

# Arbitrary complex test weights, conditional on locations.
for n in range(1,11):
    w = [complex(i-2,i*i-4) for i in range(n)]
    vals = [sum((2*c-1)*a for c,a in zip(bits,w)) for bits in product((0,1),repeat=n)]
    assert sum(vals) == 0
    def sq(x):
        return int(x.real)**2+int(x.imag)**2
    assert sum(map(sq,vals)) == len(vals)*sum(map(sq,w))
    assert Q(sum((2*sum(bits)-n)**2 for bits in product((0,1),repeat=n)),4*len(vals)) == Q(n,4)
print('Independent midpoint variance identities checked for 1 through 10 coins')
print('The spectral exclusion and the stationary law require mathematical review.')
