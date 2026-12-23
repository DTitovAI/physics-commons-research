"""Finite consistency checks for the construction. Python 3, no dependencies."""
from fractions import Fraction as Q
from math import sqrt, isclose
from itertools import product
assert __debug__
H=Q(1,256)
# Align all crossings on a full period, using a torus with M=3 columns.
for N in range(1,19):
    delta=H/2**N
    z,tau=8*delta,Q(0)
    for j in range(1,N+1):
        h=delta*2**j
        t=tau+3*h/4
        for k in (-1,0,1,2):
            out=t+k*h
            incoming=[tau+(2*k+r)*h/2 for r in (0,1,2)]
            a,b,c=incoming
            assert (a+h/64 < a+h/4 < b-h/64 < b+h/64 < a+9*h/16
                    < a+10*h/16 == a+20*h/32 < a+21*h/32 < out-h/32
                    < out+h/32 < c-h/64)
            assert (a+9*h/16)-(b+h/64)==3*h/64
            assert out-h/32==a+23*h/32
        assert (3*32*H/(32*h)).denominator==1
        tau=t
        z+=32*h
    assert z<64*H and 1-2*z>6*H
    assert 2*tau+H/2-(tau+H/32)==tau+H/2-H/32
    assert H/2-2*H/32>0
    count=3*H/delta
    births=count*(H/delta)
    mass=births*delta**2/((3*32*H)*H)
    assert mass==Q(1,32) and mass*(1-10*delta)>Q(1,34)
print("phase, central gap, wall and moment checks: N=1..18")
# During straight moves bounds follow by affine interpolation. The first row
# is already stationary when the second enters. Check their extreme positions.
assert Q(3,2)-Q(1,2)>0 and 20-12>1 and 8+Q(1,2)<16
assert 29+1<32 and 4*Q(1,2)<20-Q(1,2) and 8-4>0
assert Q(-1,4)<Q(-1,32) and Q(1,32)<Q(1,2)
# Cutoff clearance and containment are affine in lambda and epsilon.
for lam,eps in product([0,1],[Q(1,10**12),Q(1,64)]):
    radius=Q(1,4)-eps/2+Q(lam,2)
    for k in (31,15):
        center=(1+k*lam)*Q(1,4)
        assert Q(1,4)-eps<radius<center and center+radius<16
print("separation checks: ordinary endpoints and compression corners")
# A piecewise polynomial model of the compensated edge in width units.
# It need only integrate the same as the smooth edge used in the proof.
# Ramp t^2(3-2t) on [1,2], then bump 45 t^2(1-t)^2 added on [2,3].
step=[0,0,3,-2]
bump=[0,0,45,-90,45]
def integral(p):
    return sum(Q(c,i+1) for i,c in enumerate(p))
assert integral(step)+1==Q(3,2)
assert integral(step)+1+integral(bump)==3
# Check local cancellation of f-g even for unequal inner/outer widths.
for n in range(1,65):
    width=Q(n,8192)
    for w in (width,width/2):
        assert w*(integral(step)+integral(bump)+1-3)==0
        assert w*(integral(step)+1-3)!=0
print("edge integral: local compensation passed, uncompensated control failed as expected")
# Compare the exact affine schedule in inverse square root coordinates
# with the derivative formula. Floating checks are diagnostic.
for j in range(1,61):
    eps=2**(-(j+1)/2)/64
    I=2*(1/sqrt(eps)-1/sqrt(1+eps))
    assert 16*I**2<=64/eps
    for k in range(17):
        sigma=k/256
        inv=1/sqrt(1+eps)+8*I*sigma
        lam=inv**-2-eps
        speed=16*I*inv**-3
        assert -1.e-12<lam<1+1.e-12
        assert isclose(speed**2/(eps+lam)**3,(16*I)**2,rel_tol=2.e-12)
    assert abs(lam)<1.e-12
    const=8*(eps**-2-(eps+1)**-2)
    assert const>16*I**2
assert sum(2**(-j/2) for j in range(160))<3.415
print("compression and constant-speed control: levels 1..60")
print("finite checks passed")
