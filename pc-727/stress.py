"""Counterchecks of tempting stronger assertions. All examples are analytic controls."""
from math import cos, sin, pi, hypot, log, sqrt

# Smoothstep in log radius, constant outside. For k=1..N use t=log r / L.
# psi=y*f(t). Velocity differs from f(t)*e1 by at most ||f'||/L.
# Exact angular means of the first component are f + f'/(2L).
# E=int omega^2 = pi*(4*int f'^2/L + int f''^2/L^3), f' endpoints zero.
def f(t):
    return 3*t*t-2*t*t*t
def fp(t):
    return 6*t-6*t*t
def mean(t,L):
    return f(t)+fp(t)/(2*L)
print("Controls only: the log ramp is divergence free and is not an NS solution.")
for L in (16,64,256,1024):
    jumps = [abs(mean((i+1)/L,L)-mean(i/L,L)) for i in range(L)]
    E=pi*(4*(6/5)/L+12/L**3)
    assert max(jumps)<=1.5/L+3/L**2+1e-13
    assert abs(sum(jumps)-1)<1e-11
    assert E<16/L
    assert abs(mean(0,L))<1e-15 and mean(1,L)==1
    print("L=%d  energy=%.8f  maximum step=%.8f  net change=1" % (L,E,max(jumps)))

# Euler compact swirl v=(-y,x)*(1-r^2)^2 on the unit disk, zero outside.
# Its angular gradient energy dmu has radial density r*(1-r^2)^4.
# Pressure chosen zero outside. Bernoulli head is positive at r^2=1/2.
s=0.5
pressure=-(1-s)**5/10
head=pressure+0.5*s*(1-s)**4
assert head>0 and abs(head-0.0125)<1e-15
assert abs(-1/60+0.5*(1/2-4/3+6/4-4/5+1/6))<1e-14
print("Compact Euler swirl: head at r^2=1/2 is %.6f, exterior head 0." % head)

# Solenoidal bump in a uniform stream, shifted away from the origin.
# psi=y - 2*y*(1-((x-3)^2+y^2))_+^3. At (3,0) the first component is -1.
# On physical scale s=sqrt(R), the squared discrepancy divided by R^2
# is O(1/R), although it persists on a ball of radius 0.1*s.
def bump(x,y):
    q=max(0.,1-(x-3)**2-y*y)
    return 1-2*q**3+12*y*y*q*q,-12*y*(x-3)*q*q
for j in range(1,11):
    for i in range(256):
        t=2*pi*i/256
        u,v=bump(3+j/100*cos(t),j/100*sin(t))
        assert u < -0.8
for R in (64,1024,16384):
    t=sqrt(R)
    assert 4*t<R and 0.1*t<2.5*t
    print("R=%d  bump support area fraction=%.8f  center axial velocity=-1" % (R,1/R))
print("The swirl is Euler only. The shifted bump tests geometry only.")

