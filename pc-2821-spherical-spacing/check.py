"""Finite checks of normalizations and potential failure modes, standard library only."""
from math import sin, cos, tan, exp, expm1, pi, sqrt, log, asin
from random import Random

rng = Random(2821)
a = sqrt(2/sqrt(3))
phi = lambda m: m*tan(pi/m)/4
slope = (tan(pi/6)-(pi/6)/(cos(pi/6)**2))/4
assert abs(a*a*phi(6)-1) < 1e-14
for m in range(3, 257):
    gap=phi(m)-phi(6)-slope*(m-6)
    assert gap>0 if m!=6 else abs(gap)<1e-15
# The tangent-plane offset follows independently from equal dot products.
for _ in range(800):
    R=rng.uniform(2,80)
    chord=rng.uniform(a/2,2*a)
    angle=2*asin(chord/(2*R))
    offset=R*tan(angle/2)
    assert abs(offset*sin(angle)+R*cos(angle)-R)<1e-11
    assert offset>=chord/2
    area=2*pi*R*R*(1-cos(angle))
    assert abs(area-pi*chord**2)<1e-10
print('254 polygon supports and 800 chord, area and bisector checks passed')
# Quadrature of the total Gaussian relative to surface area by polar angle.
def quad(f,a,b,n=2048):
    h=(b-a)/n
    return h*(f(a)+f(b)+sum((4 if k%2 else 2)*f(a+k*h) for k in range(1,n)))/3
for R in (1.3,4,20):
    for z in (0.001,0.7,10,60):
        t=z/(4*R*R)
        J=-pi*expm1(-4*t*R*R)/t
        integral=2*pi*R*R*quad(lambda x: sin(x)*exp(-2*R*R*t*(1-cos(x))),0,pi)
        assert abs(integral/J-1)<5e-10
        assert abs(integral/(J/2)-1)>0.99
print('12 polar integrals passed. The half-area normalization fails all 12.')
# Check Poisson normalization using independent direct and reciprocal bases.
def theta(t,dual=False):
    return sum(exp(-t*((i/a)**2+((2*j-i)/(a*sqrt(3)))**2 if dual else
                       a*a*(i*i+i*j+j*j)))
               for i in range(-44,45) for j in range(-44,45))
for t in (0.2,0.45,1,pi,6,12,20):
    assert abs(theta(t)-pi/t*theta(pi*pi/t,True))<2e-11
print('7 direct versus reciprocal theta comparisons passed')
# Scaled ordered inverse-square energy of the vertices of a regular tetrahedron.
R=sqrt(4/(4*pi))
d2=8/3
scaled=quad(lambda t: 3*exp(-R*R*d2*t),0,46,4096)
assert abs(scaled-4*pi*(12/d2)/16)<5e-10
assert abs(scaled-4*pi*(6/d2)/16)>1
# Explicit constants from the deleted cap, with f=q/(8m).
for b in (0.05,0.5,1,3):
    for exponent in (60,120,240,480):
        n=1<<exponent
        q=int(b*n/log(n))
        m=n+q
        f=q/(8*m)
        R2=n/(4*pi)
        d2=R2*q/(2*m)
        t=n**(-0.5)
        loss=exp(-t*d2)/(-expm1(-4*R2*t))
        assert (1-loss)**2 >= (1+f/2)*(1-f)
        assert abs(4*f-q/(2*m))<1e-14
        low=f/2*pi*(log(n)/2)*(-expm1(-4*R2*t))
        assert b/128*0.9<low/(4*pi)<=b/128+1e-14
        for C in (1,10,1000):
            observed=sqrt(n/m)*(1-C*m**(-1/6))-(1-b/log(n))
            enough=C*m**(-1/6)<=b/(2*log(n))
            if enough:
                assert observed>=0
            if exponent==480:
                assert enough
            if b==0.05 and exponent==60 and C==1:
                assert not enough and observed<0
print('Tetrahedron ordered-pair convention and 16 empty-cap checks passed')
print('The local limit and energy comparison use the proof, not a finite sample.')
