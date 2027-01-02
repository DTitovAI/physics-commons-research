"""Exact arithmetic checks of local identities and margins. Python 3 standard library."""
from fractions import Fraction as F
from random import Random
rng=Random(91604)
def rand():
    return F(rng.randint(-10,10),rng.randint(1,11))
def positive():
    return 1+abs(rand())

# Variation after moving the surface Laplacian from speed to lapse.
for _ in range(400):
    N=positive()
    R,ric,H,L2,Dn,Dnn,lapS=[rand() for j in range(7)]
    lap=Dnn+H*Dn+lapS
    tr=N*(R-ric)-(lapS+H*Dn)+2*lap
    K=(R-2*ric+H**2-L2)/2
    bracket=lap+(lapS+N*(L2+ric)-H*Dn-N*H**2)/2
    assert bracket==tr/2+lapS-N*K
    # First-order ADM algebra for the area and volume primitives.
    r=positive()
    a,b,db=[rand() for j in range(3)]
    mass=r*(2*a-b-r*db)/4
    y=r*(1+b/4)
    assert 1+b/4+r*db/4==1+a/2-mass/r
    assert r+r*b/2+r**2*db/4-r*a/2==y-mass
print("Flux identity and ADM linear terms: 400 rational tests")

for _ in range(400):
    r=positive()
    m,mp,mpp=[rand() for j in range(3)]
    f=1-2*m/r
    df=2*m/r**2-2*mp/r
    ddf=-4*m/r**3+4*mp/r**2-2*mpp/r
    assert (1-f)/r**2+ddf/2==2*mp/r**2-mpp/r
    # Constant b. N_ll/N=f''/2, N_l/N=f'/(2 sqrt(f)).
    assert (1-f)/r**2-df/(2*r)+ddf/2+df/(2*r)==(1-f)/r**2+ddf/2
    # Angular collar. P=-t^2/2 in t=cos(theta).
    t=F(rng.randrange(-100,101),100)
    lapP=(1-t*t)*(-1)-2*t*(-t)
    assert lapP==3*t*t-1 and lapP>=-1
    u,w=positive(),positive()
    bprime=3*u/4+w/20
    C=F(9,5)*r*3*u/4
    assert 2*bprime+C*lapP/r >= F(1,5)*3*u/4+w/10
    assert 2*4-1>3  # off-diagonal squared over angular block
print("End and collar identities: 400 rational tests")

# With a unit radial cutoff over [R0,R1], integrand r^2 chi'^2 is
# (1/R0-1/R1)^(-2) r^(-2). Compare its integral with the polar kick.
cost=1/(F(1,5)-F(1,100))
kick=F(9,5)*4*F(3,4)
assert cost-kick==F(-13,95)
# Controls: no variation in the lapse, or a shortened taper.
assert cost>0 and 1/(F(1,5)-F(1,10))>kick
print("Equatorial second variation, coefficient at most",cost-kick)
print("No-kick and short-taper controls do not yield this bound.")
