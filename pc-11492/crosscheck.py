"""Scalar trace, direct-flux and packet tests independent of tree enumeration."""
from math import sqrt, pi, exp, cos, fsum
from fractions import Fraction as Q
assert __debug__

# Polynomial weights for the two interaction orientations.
for m in range(1,1001):
    w=Q(1,(1+m)**4)
    upper=Q(1,(2+m)**4)
    assert w*m*m<=1 and w*w*(m+1)**2/upper<=Q(81,64)
    if m==1:assert w*w*(m+1)**2/upper==Q(81,64)
    assert w/upper<16
    # h powers of the trace identity at an arbitrary h.
    h=Q(1,m+1)**2
    assert (m+1)**6==h**(-3)
print('Both weighted interaction bounds checked for 1000 adjacent levels.')

# Direct return after the last birth in a single wave channel.
# beta=1. The real part of the one-sided transform tends to half of
# the whole Gaussian integral. Test the damping with a nonzero old frequency.
def integral(h,k,v,xi,damping):
    def term(t):
        s=h*t
        # Integral of (xi-r*k)^2+(r*k)^2 for r from 0 to s.
        damp=s*(xi*xi-xi*k*s+2*k*k*s*s/3)
        return cos(k*v*t)*exp(-.5*(k*t)**2-damping*damp)
    step=12/abs(k)/16384
    return fsum(term((i+.5)*step) for i in range(16384))*step
for k in (-2.,.75,3.):
    for v in (-.3,1.2):
        target=sqrt(pi/2)*exp(-v*v/2)/abs(k)
        bare=integral(0.,k,v,.8,1.1)
        small=integral(1e-6,k,v,.8,1.1)
        assert abs(bare-target)<1e-12
        assert abs(small-target)<5e-6 and abs(2*small-target)>.1
print('One-sided Gaussian returns verified in 6 cases. Factor-of-two mutation rejected.')

# Single age column U=(1,0), a(s,v)=exp(-s-|v|^2/2).
# Exact v integration gives sqrt(pi) int exp(-h^2 z^2)/(1+z^2) dz.
# At h=0 formula (6) gives pi^(3/2). Use z=tan(t).
from math import tan
def packet(h):
    dt=pi/2/16384
    return 2*sqrt(pi)*dt*fsum(exp(-(h*tan((j+.5)*dt))**2) for j in range(16384))
ratios=[packet(x)/pi**1.5 for x in (.2,.02,.002)]
assert 0<ratios[0]<ratios[1]<ratios[2]<1 and ratios[2]>.997
print('One-age norm divided by limiting mass',*[round(x,6) for x in ratios])
