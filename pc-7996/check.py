"""Numerical check of the two vacuum signs using the relativistic turning cubic."""
import math as m
assert __debug__
def root(f, l, r):
    fl=f(l)
    assert fl*f(r)<0
    for _ in range(76):
        x=(l+r)/2
        if fl*f(x)>0:
            l=x
        else:
            r=x
    return (l+r)/2

def orbit(a, ecc, z, n):
    # x=r/a. Factor a*x^3*(E^2-U^2) before evaluating dt/du.
    E=1+z/a
    g=1-ecc*ecc
    c=-2*z-z*z/a
    def cubic(x):
        return ((-c*x+2)*x-g)*x+2*g/a
    r0=root(cubic,0,.3)
    lo=root(cubic,.5,g)
    hi=root(cubic,g,2)
    du=m.pi/n
    points=[]
    for k in range(n):
        u=(k+.5)*du
        x=(lo+hi-(hi-lo)*m.cos(u))/2
        rad=c*(x-r0)*(hi-lo)**2*m.sin(u)**2/(4*x**3)
        alpha2=1-2/(a*x)
        # dt/a^(3/2) and a^2*w^2/r.
        dt=du*E/(alpha2*m.sqrt(c*(x-r0)/x**3))
        points.append((dt,rad/(alpha2*x)))
    half=m.fsum(dt for dt,f in points)
    t=0
    accum=[]
    for dt,fac in points:
        th=m.pi*(t+.5*dt)/half
        accum.append(fac*m.cos(th)*m.sin(th)*m.pi*dt/half)
        t+=dt
    return (m.pi/half)**2,m.fsum(accum)/ecc**3

for a in [10000,1000000]:
    e=.08
    omega,ratio=orbit(a,e,-.5,16384)
    coarse=orbit(a,e,-.5,4096)[1]
    assert 1.25<ratio<1.55 and abs(ratio-coarse)<2e-6
    band=[orbit(a,e,-.5-j*.00025,1024)[0] for j in range(12)]
    assert all(y>x for x,y in zip(band,band[1:]))
    print('a',a,'e',e,'scaled omega^2 %.7f, a^2 I/e^3 %.7f'%(omega,ratio))
print('Vacuum signs on sampled orbits verified numerically.')
