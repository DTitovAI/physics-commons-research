"""Local numerical falsification checks. No external data or network required."""
from math import pi
import numpy as np
from numpy.polynomial.legendre import leggauss
xg, wg = leggauss(148)
def rule(end):
    return (xg+1)*end/2, wg*end/2

def bessel(x):
    f=np.sin(x)/x
    g=(f-np.cos(x))/x
    return f,g,3*g/x-f

def G(x):
    f,g,_=bessel(x)
    return f*f+g*g-2*f*g/x

lo,hi=2.,2.1
for _ in range(55):
    r=(lo+hi)*.5
    f,g,_=bessel(r)
    if f>g:
        lo=r
    else:
        hi=r
R=(lo+hi)/2
B=G(R)
# k=C=M=1, only for checking dimensionless identities
r,w=rule(R)
f,g,j2=bessel(r)
P=G(r)-B
H=g*g-f*j2
p=P-2*H/3
assert P.min()>0 and H.min()>0 and B>0
err=[]
for x in (.05,.6,1.,R,4.,9.,18.):
    f1,g1,j=bessel(x)
    u,du=rule(x)
    err.append(abs(g1**2-f1*j-2*(du @ (u*bessel(u)[1])**2)/x**3))
assert max(err)<1.e-12
laue=abs(w @ (p*r*r))
assert laue<1.e-12
D0=-8*pi/3*(w @ (r**4*P))
assert abs(D0-4*pi*(w @ (p*r**4)))<1.e-12 and D0<0
print('root, bag pressure, D(0) in test units',*(round(x,10) for x in (R,B,D0)))
print('Bessel integral error and Laue error below 1e-12')
# Trace in R3 and the lift in R5. Avoid cancellation in Omega5.
def sphere(z):
    return np.where(abs(z)<.04,1-z**2/10+z**4/280-z**6/15120,
                    3*(np.sin(z)-z*np.cos(z))/z**3)
for q in (.2,1,3,7,11):
    D3=-24*pi/q**2 * (w @ (p*r*r*np.sinc(q*r/pi)))
    D5=-8*pi/3 * (w @ (r**4*P*sphere(q*r)))
    assert abs(D3-D5)<1.e-10
print('3D trace vs 5D radial transform at five transfers within 1e-10')
# Direct inversion for a Gaussian times a polynomial
q,dq=rule(12)
for a in (1.8,2.,2.5,3.):
    for x in (0.,.2,1.5,4.):
        Om=np.ones_like(q) if x==0 else sphere(x*q)
        inv=(dq @ (q**4*(1-q*q)*np.exp(-a*q*q)*Om))/(12*pi**3)
        exact=(4*pi*a)**(-2.5)*np.exp(-x*x/(4*a))*(1-5/(2*a)+x*x/(4*a*a))
        assert abs(inv-exact)<1.e-13
d=(.73*np.subtract.outer(np.arange(5),np.arange(5)))**2
G0=np.exp(-2*d)
ratio=5*np.sum(d*G0)/np.sum(G0)
assert ratio>1.05
print('grid ratio %.10f, unnormalized all-ones form %.8f'%(ratio,np.sum(G0)**5*(1-ratio)))
for mass in (1.,2.,1836.):
    mu=mass/(1+mass)
    gap=(mass+1)/mu-1
    assert gap>=3 and abs(gap-(1+mass+1/mass))<1.e-10
print('Coulomb diagonal obstruction checked algebraically at three mass ratios')
print('PASS')
