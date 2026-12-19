"""Finite checks of constants, signs, flux and counting. Python 3.9+."""
import cmath
from fractions import Fraction as Q
import math
import random
from math import pi, sqrt, log1p

if not __debug__:
    raise RuntimeError("Use assertions")

# Lengths in multiples of pi, station density in units 1/pi.
beta, rho = Q(3), Q(1, 2)
p = (rho-1/beta)/(1-1/beta)
assert p == Q(1, 4)
assert (1-p)/(beta*rho) == Q(1, 2)
assert (1+p)*2 == Q(5, 2)
assert (1+p)/4 == Q(5, 16)
print("active fraction", p, "inactive count fraction", (1-p)/(beta*rho))
print("coefficient %.12f" % sqrt(2*(1+p)/pi))
for n in [100, 101, 2000, 5001, 10**6]:
    d1, d2 = Q(19, 20), Q(29, 10)
    s = (rho-1/d2)/(1/d1-1/d2)
    m = round(s*2*n/d1)
    left, right = s*2*n/m, (1-s)*2*n/(n-m)
    assert 0<m<n and Q(1,2)<left<1 and 2<right<3
    assert m*left+(n-m)*right == 2*n
print("rounded layouts 5")

# Stereographic and vertical derivative comparisons. The derivative
# variables are y derivatives. Use both choices of the larger modulus.
def A(z):
    return z.conjugate()/(1+abs(z)**2)
def w(z):
    return abs(z)**2/(1+abs(z)**2)
def slope(z,d):
    return (A(z)*d).real
rng = random.Random(3651)
def draw():
    return 10**rng.uniform(-7,7)*cmath.exp(2j*pi*rng.random())
counts = [0,0]
for it in range(25000):
    y=rng.uniform(-0.25, 0.25)
    B=cmath.exp(2*y+2j*pi*rng.random())
    V, Vy, R, Ry = [draw() for j in range(4)]
    if it%3 == 0:
        R=Ry=0
    if it%3 == 1:
        R=-B*V+draw()
    U, Uy=B*V+R, B*(2*V+Vy)+Ry
    counts[abs(V)>abs(U)] += 1
    assert abs(A(U)-A(V))*math.hypot(1,abs(U))*math.hypot(1,abs(V)) <= abs(U-V)*(1+1e-10)+1e-8
    su,sv=abs(Uy)/(1+abs(U)**2),abs(Vy)/(1+abs(V)**2)
    err = abs(slope(U,Uy)-slope(V,Vy)-2*max(w(U),w(V)))
    scale = abs(R)+abs(Ry)+(abs(y)+abs(R))*(su+sv)
    assert err <= 20*scale+1e-6*(1+abs(slope(U,Uy))+abs(slope(V,Vy)))
assert min(counts)>2000
print("derivative tests",sum(counts),"both orders verified")

def pair(z):
    x=[0,pi/2,pi/2+3*pi,4*pi]
    a=[1j,0,-0.1+0.8j,1e-6]
    assert all(pi/2-1e-12<=q-r<=3*pi+1e-12 for q,r in zip(x[1:],x))
    f=sum(c/(z-t) for t,c in zip(x,a))
    g=sum(c*cmath.exp(2j*t)/(z-t) for t,c in zip(x,a))
    def residual(s):
        return sum(c*cmath.exp(1j*s*(t-z)) for t,c in zip(x,a))
    m=2000
    def quad(fun):
        return (fun(0)+fun(2)+sum((4 if i%2 else 2)*fun(2*i/m) for i in range(1,m)))*2/(3*m)
    D=1j*quad(residual)
    Dy=1j*quad(lambda s:s*residual(s))
    fy=-1j*sum(c/(z-t)**2 for t,c in zip(x,a))
    gy=-1j*sum(c*cmath.exp(2j*t)/(z-t)**2 for t,c in zip(x,a))
    B=cmath.exp(-2j*z)
    assert abs(f-B*g-D)<1e-8
    assert abs(fy-B*(gy+2*g)-Dy)<1e-8
    return abs(f-B.conjugate()*g-D)
assert max(pair(z) for z in [0.2+0.1j, 1.56-0.15j, pi-0.04j,11+0.02j]) > 0.1
print("phase, derivative and wrong-phase control passed")

# A single pole with residue t has spherical derivative
# t/(r^2+t^2). The integral on radius h is pi*h^2/(h^2+t^2).
# Its flux h*d_r u at h is -t^2/(h^2+t^2).
for t in [Q(1),Q(1,10**6),Q(1,10**25)]:
    h=Q(1, 7)
    local=h*h/(h*h+t*t)
    flux=-t*t/(h*h+t*t)
    assert local-1==flux
    if t<Q(1,10):assert local>1-Q(1,10**9)
    assert local != flux
print("one-pole formula and omitted-pole control passed")

# Independent sign check on a rational field with two poles.
# For the line y=0.25, there are no poles above it. For a box
# [-m,m] x [0.25,m], the outward derivative integrates to twice
# the spherical area. Direct midpoint quadrature on both sides.
def sample(z):
    h=0.6/(z+0.5)+(0.1+0.3j)/(z-0.5)
    d=-0.6/(z+0.5)**2-(0.1+0.3j)/(z-0.5)**2
    return slope(h,d),slope(h,1j*d),abs(d)**2/(1+abs(h)**2)**2
m=2
dy=1/320
X=[-m+(i+0.5)*dy for i in range(2*m*320)]
Y=[0.25+(i+0.5)*dy for i in range(m*320-80)]
flux=sum(sample(x+m*1j)[1]-sample(x+0.25j)[1] for x in X)
flux+=sum(sample(m+1j*y)[0]-sample(-m+1j*y)[0] for y in Y)
flux*=dy
mass=2*dy**2*sum(sample(x+1j*y)[2]for x in X for y in Y)
assert mass>0.1 and abs(flux-mass)<0.0001
print("box flux %.7f and twice spherical area %.7f" % (flux,mass))
