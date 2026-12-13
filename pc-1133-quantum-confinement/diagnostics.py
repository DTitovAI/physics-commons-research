"""Numerical ODE cross-check. These integrations are illustrative, not certificates."""
from math import sin, cos, sqrt, exp, log, atan2, hypot

def step(fun, x, y, dt):
    def add(v,h):
        return tuple(a+h*b for a,b in zip(y,v))
    k1 = fun(x,y)
    k2 = fun(x+dt/2,add(k1,dt/2))
    k3 = fun(x+dt/2,add(k2,dt/2))
    k4 = fun(x+dt,add(k3,dt))
    return add(((a+2*b+2*c+d)/6 for a,b,c,d in zip(k1,k2,k3,k4)),dt)

def potential(r,y):
    if r <= 5: z = 0.
    elif r >= 6: z = 1.
    else:
        a,b = exp(-1/(r-5)),exp(-1/(6-r))
        z = a/(a+b)
    h = (r+1)**(-0.15)/16
    return (1-z)/4+z*h*(2-y)

def phase(r,params):
    t,p,H = params
    y = sin(2*t)
    Q = potential(r,y)
    return (1-Q*sin(t)**2, Q*y/2,(r+1)**(-0.15)/16)

def direct(r,pair):
    u,v = pair
    Q = potential(r,2*u*v/(u*u+v*v))
    return v,(Q-1)*u

def run(N):
    # d=3. Regular reduced solution in the constant core.
    k = sqrt(3)/2
    u,v = sin(5*k)/k, cos(5*k)
    p0 = log(hypot(u,v))
    a = (atan2(u,v),p0,0.0)
    b = (u,v)
    dt = 1/N
    err = 0.
    for i in range(123*N):
        r = 5+i*dt
        a = step(phase,r,a,dt)
        b = step(direct,r,b,dt)
        t,p,H = a
        err = max(err,hypot(b[0]-exp(p)*sin(t),b[1]-exp(p)*cos(t)))
    return err,a,p0

e1,_,_ = run(32)
e2,a,p0 = run(64)
assert e2 < 2e-7 and e1 > 7*e2
print("d=3 independent radial vs phase equations on [5,128]")
print("maximum discrepancy < 2e-7 and refinement improves it by > 7")
for i in range((2048-128)*32):
    a = step(phase,128+i/32,a,1/32)
ratio = (a[1]-p0)/a[2]
assert -0.29 < ratio < -0.21
print("log amplitude change divided by integrated h at 2048:", format(ratio,'.5f'))
print("The diagnostic uses a power envelope, not the general slow-growth schedule.")
