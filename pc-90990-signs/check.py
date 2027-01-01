"""Exact checks of the cutoff certificate and limiting scalar identities.
No simulation or finite-epsilon sign certification. Run without -O.
"""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Use normal Python with assertions enabled.")
one = F(1)
half = one/2


def params(n):
    return half+n/16, F(7, 10)+n/40, half+n/10, half+n/32, F(2, 5)


# Every expression below is a polynomial of degree <=2 on 0<=n<=1.
# Strictly positive Bernstein coefficients certify its sign on the whole interval.
def margins(n):
    b, x, y, z, w = params(n)
    return {
        "1 - eta1": 1-x,
        "b - eta1^2": b-x*x,
        "eta1 - eta2": x-y,
        "(eta2-b)/n": F(1, 10)-F(1, 16),
        "(b-eta3)/n": F(1, 16)-F(1, 32),
        "(eta3-1/2)/n": F(1, 32),
        "1/2 - eta4": half-w,
        "dense negative margin": x+b-1-n/4,
        "dense positive margin / n": F(63, 320)-F(13, 80)
    }


def bernstein(func):
    u, v, w = (func(n) for n in (F(0), half, one))
    return u, 2*v-(u+w)/2, w


for name in margins(one):
    coefs = bernstein(lambda n: margins(n)[name])
    assert min(coefs) > 0
    print(name, "positive coefficients", " ".join(map(str, coefs)))
lo = bernstein(lambda n: params(n)[0]*(1-params(n)[0]))
assert min(lo) == F(63, 256) and max(lo) == F(1, 4)
assert min(lo)/(1+max(lo)) == F(63, 320)
print("b(1-b) coefficients", " ".join(map(str, lo)))

# Independent spot checks of the limiting algebra, including near boundary values.
grid = [F(i, 50) for i in range(1, 50)]
count = 0
for n, theta in product(grid, repeat=2):
    b, x, y, z, w = params(n)
    assert 1 > x > y > b > z > half > w and x*x < b
    star = -n*b*(1-b)
    for eta in (x, y):
        direct = (eta-eta**2)-(b-b**2)
        net = direct-star*((eta-b)+theta*direct)
        assert net == (eta-b)*((1-theta*star)*(1-eta-b)-star)
        assert (net < 0 if eta == x else net > 0)
    for eta in (z, w):
        h = 1-2*eta
        H = -n*eta*(1-eta)
        D = 1-n*(1-eta)-theta*H
        assert 0 < 1-n < D < 1
        P = (1-n)/D
        nc = (1+theta*h)/D
        mc = h+(1+theta*h)*H/D
        assert P*(mc-H*nc) == P*h
        assert (P*h < 0 if eta == z else P*h > 0)
    count += 1
print(count, "rational pairs (n, theta) with the predicted four nonzero-cut signs")

# Exact finite-epsilon hidden means, tested in the two affine coefficients.
for n,theta,eta in product([F(1,5),F(4,5),F(99,100)], [F(1,100),F(1,2),F(99,100)],[F(2,5),F(21,40)]):
    H=-n*eta*(1-eta)
    for m in [16,64,256]:
        r=eta**m
        # Moments over [0,d] of 1,h,v,hv against kf with epsilon=1/m.
        L=n*(1-eta)
        J=n*(1-eta*r)/(1+m)
        K=n*(1-eta*eta*r)/(2+m)
        V=L-2*J
        HV=H-2*J+4*K
        u,v,w,z=1-L,-H,-theta*V,1-theta*HV
        det=u*z-v*w
        assert det>0
        def coeff(s,t):return ((s*z-v*t)/det,(u*t-w*s)/det)
        a,b=coeff(1,theta*(1-r))
        c,d=coeff(0,1)
        factor = theta*(HV-H*(1-r))
        assert c-H*a == factor*c and d-H*b == 1+factor*d
        for h in (-1,1):
            e=abs(c+h*d-H*(a+h*b)-h)
            assert e<100/m
print("54 rational hidden-branch integral equations, identity (13) verified exactly")
print("PASS. The stochastic estimates and the positive zero-cut sign use the proof.")
